//! `CommandAdapter`: runs an external read simulator described by an adapter TOML.
//!
//! argv is rendered from the job, the adapter definition and resolved paths only (never pack
//! data) and spawned without a shell. One job runs in its own empty directory.

use std::collections::BTreeMap;
use std::fs;
use std::io::Read;

use flate2::read::MultiGzDecoder;
use std::path::{Path, PathBuf};

use tralala_core::adapter::{
    AdapterDef, AdapterKind, Determinism, FastqRecord, HaploidJob, Quantity, ReadSimulator,
    SimReads, nanosim_origin,
};
use tralala_core::{Error, Result};

use crate::io::{read_fastq, write_fasta};

mod cmd;
pub(crate) use cmd::Cmd;

type Origin = Option<(u64, u64, char)>;

/// A `kind = "command"` adapter bound to a working directory.
#[derive(Debug, Clone)]
pub(crate) struct CommandAdapter {
    def: AdapterDef,
    /// Directory of the adapter TOML; a relative executable containing `/` resolves against it.
    adapter_dir: PathBuf,
    /// Each job runs in `work_dir/{record}`, which must not exist or be empty.
    work_dir: PathBuf,
}

impl CommandAdapter {
    pub(crate) fn new(def: AdapterDef, adapter_dir: &Path, work_dir: &Path) -> Result<Self> {
        if def.kind != AdapterKind::Command {
            return Err(Error::InvalidAdapter {
                id: def.id,
                problems: vec!["not a command adapter".into()],
            });
        }
        Ok(Self {
            def,
            adapter_dir: adapter_dir.to_path_buf(),
            work_dir: work_dir.to_path_buf(),
        })
    }

    fn err(&self, reason: impl Into<String>) -> Error {
        Error::Simulator {
            id: self.def.id.clone(),
            reason: reason.into(),
        }
    }

    fn cmd(&self) -> Cmd<'_> {
        Cmd {
            dir: &self.adapter_dir,
            timeout_s: self.def.timeout_s,
        }
    }

    fn executable(&self) -> PathBuf {
        self.cmd()
            .resolve(self.def.executable.as_deref().unwrap_or_default())
    }

    /// Placeholder values for one job; unset quantities are simply absent.
    fn values(
        &self,
        job: &HaploidJob<'_>,
        out_dir: &Path,
        input: &Path,
    ) -> Result<BTreeMap<String, String>> {
        let (q, _) =
            tool_quantity(&self.def, job.quantity, job.sequence.len()).map_err(|e| self.err(e))?;
        let (key, value) = match q {
            Quantity::Coverage(c) => ("coverage", c.to_string()),
            Quantity::Reads(n) => ("reads", n.to_string()),
        };
        let path = |p: &Path| {
            p.to_str()
                .map(String::from)
                .ok_or_else(|| self.err("non-UTF-8 path"))
        };
        let mut v = BTreeMap::from([
            ("input".to_string(), path(input)?),
            ("out_dir".into(), path(out_dir)?),
            ("prefix".into(), path(&out_dir.join("sim"))?),
            ("seed".into(), self.def.map_seed(job.seed).to_string()),
            ("threads".into(), job.threads.to_string()),
            (key.into(), value),
        ]);
        v.extend(
            self.def
                .params
                .iter()
                .map(|(k, val)| (format!("param.{k}"), val.clone())),
        );
        Ok(v)
    }

    /// Full argv (`argv[0]` = executable). Unset tokens drop with their flag if listed in
    /// `optional_pairs`, otherwise they are an error.
    fn render(&self, values: &BTreeMap<String, String>) -> Result<Vec<String>> {
        let mut argv = vec![self.executable().to_string_lossy().into_owned()];
        for (i, token) in self.def.args.iter().enumerate() {
            if let Some(t) = self.render_token(token, values)? {
                argv.push(t);
                continue;
            }
            let flag = i.checked_sub(1).map(|j| &self.def.args[j]);
            let optional = self
                .def
                .optional_pairs
                .iter()
                .any(|[f, ph]| Some(f) == flag && ph == token);
            if !optional || argv.len() < 2 {
                return Err(self.err(format!(
                    "placeholder in {token:?} is unset and not optional"
                )));
            }
            argv.pop();
        }
        Ok(argv)
    }

    /// The `post` commands as they will run (`argv[0]` resolved like `executable`).
    fn render_post(&self, values: &BTreeMap<String, String>) -> Result<Vec<Vec<String>>> {
        let c = self.cmd();
        (self.def.post.iter().enumerate())
            .map(|(i, cmd)| {
                c.render_all(cmd, values, &format!("post[{i}]"))
                    .map_err(|e| self.err(e))
            })
            .collect()
    }

    fn render_token(
        &self,
        token: &str,
        values: &BTreeMap<String, String>,
    ) -> Result<Option<String>> {
        Cmd::render_token(token, values).map_err(|e| self.err(e))
    }

    fn run(&self, argv: &[String], out_dir: &Path, log: &str) -> Result<()> {
        self.cmd().run(argv, out_dir, log).map_err(|e| self.err(e))
    }

    /// First non-empty output line of `version_cmd`. An empty `version_cmd` declares that the
    /// tool has no version flag (recorded as "unknown"); a probe that fails is a hard error.
    fn version(&self) -> Result<String> {
        if self.def.version_cmd.is_empty() {
            return Ok("unknown".into());
        }
        Cmd::version(&self.executable(), &self.def.version_cmd, None).map_err(|e| {
            self.err(format!(
                "{e}; set version_cmd = [] if the tool has no version flag"
            ))
        })
    }

    /// Files matching a rendered output pattern, sorted.
    fn files(&self, pattern: &str, values: &BTreeMap<String, String>) -> Result<Vec<PathBuf>> {
        let rendered = self.render_token(pattern, values)?.ok_or_else(|| {
            self.err(format!(
                "output pattern {pattern:?} uses an unset placeholder"
            ))
        })?;
        let files = glob(Path::new(&rendered)).map_err(|e| self.err(format!("{rendered}: {e}")))?;
        if files.is_empty() {
            return Err(self.err(format!("no output matches {rendered}")));
        }
        Ok(files)
    }

    /// Whole output file, gunzipped when it ends in `.gz` (multi-member gzip included).
    // ponytail: buffers the file (reads are collected in memory anyway); upgrade: stream into
    // read_fastq when outputs reach GBs.
    fn read_output(&self, f: &Path) -> Result<Vec<u8>> {
        let err = |e: std::io::Error| self.err(format!("{}: {e}", f.display()));
        let raw = fs::read(f).map_err(err)?;
        if f.extension().is_none_or(|e| e != "gz") {
            return Ok(raw);
        }
        let mut out = Vec::new();
        MultiGzDecoder::new(raw.as_slice())
            .read_to_end(&mut out)
            .map_err(err)?;
        Ok(out)
    }

    fn reads(&self, pattern: &str, values: &BTreeMap<String, String>) -> Result<Vec<FastqRecord>> {
        let mut out = Vec::new();
        for f in self.files(pattern, values)? {
            let bytes = self.read_output(&f)?;
            out.extend(
                read_fastq(bytes.as_slice())
                    .map_err(|e| self.err(format!("{}: {e}", f.display())))?,
            );
        }
        Ok(out)
    }

    fn origins(
        &self,
        r1: &[FastqRecord],
        values: &BTreeMap<String, String>,
        hap_len: u64,
    ) -> Result<Vec<Origin>> {
        let spec = self
            .def
            .origin
            .as_ref()
            .ok_or_else(|| self.err("no [origin]"))?;
        match spec.kind.as_str() {
            "haplotype_only" => Ok(vec![None; r1.len()]),
            "name_regex" => r1
                .iter()
                .map(|r| spec.name_origin(&r.name).map_err(|e| self.err(e)))
                .collect(),
            "nanosim" => r1
                .iter()
                .map(|r| nanosim_origin(&r.name, hap_len).map_err(|e| self.err(e)))
                .collect(),
            "maf" | "maf_zmw" | "sam" => {
                let truth = self.def.outputs.as_ref().and_then(|o| o.truth.as_deref());
                let truth = truth.ok_or_else(|| self.err("this origin needs outputs.truth"))?;
                let parse = if spec.kind == "sam" {
                    parse_sam
                } else {
                    maf_origins
                };
                let mut map = BTreeMap::new();
                for f in self.files(truth, values)? {
                    let text = String::from_utf8(self.read_output(&f)?)
                        .map_err(|e| self.err(format!("{}: {e}", f.display())))?;
                    map.extend(
                        parse(&text).map_err(|e| self.err(format!("{}: {e}", f.display())))?,
                    );
                }
                if spec.kind == "maf_zmw" {
                    let spans = map.into_iter().filter_map(|(k, v)| Some((k, v?))).collect();
                    map = zmw_spans(&spans)
                        .map_err(|e| self.err(e))?
                        .into_iter()
                        .map(|(k, v)| (k, Some(v)))
                        .collect();
                }
                r1.iter()
                    .map(|r| {
                        let key = match spec.kind.as_str() {
                            "maf_zmw" => zmw(&r.name).map_err(|e| self.err(e))?,
                            "sam" => mate_key(&r.name),
                            _ => &r.name,
                        };
                        map.get(key).copied().ok_or_else(|| {
                            self.err(format!("read {} not in the truth file", r.name))
                        })
                    })
                    .collect()
            }
            k => Err(self.err(format!("origin kind {k:?} unsupported"))),
        }
    }

    /// R1 and R2 pair by position; counts must match and names agree up to a /1, /2 suffix.
    fn check_mates(&self, r1: &[FastqRecord], r2: &[FastqRecord]) -> Result<()> {
        if r2.len() != r1.len() {
            return Err(self.err("R1 and R2 have different read counts"));
        }
        // Mates pair by position; their names must agree up to a /1, /2 suffix.
        let key = |n: &str| {
            n.strip_suffix("/1")
                .or_else(|| n.strip_suffix("/2"))
                .unwrap_or(n)
                .to_string()
        };
        if let Some((i, (a, b))) = r1
            .iter()
            .zip(r2)
            .enumerate()
            .find(|(_, (a, b))| key(&a.name) != key(&b.name))
        {
            return Err(self.err(format!(
                "mate {}: R1 {:?} and R2 {:?} differ",
                i + 1,
                a.name,
                b.name
            )));
        }

        Ok(())
    }

    /// Fresh `work_dir/{record}` with the haplotype written as `{record}.fa`.
    fn prepare(&self, job: &HaploidJob<'_>) -> Result<(PathBuf, PathBuf)> {
        let r = job.record;
        if r.is_empty()
            || r == "."
            || r == ".."
            || r.contains(['/', '\\'])
            || r.contains(char::is_whitespace)
        {
            return Err(self.err(format!("record name {r:?} is not a safe file name")));
        }
        let out_dir = self.work_dir.join(r);
        let io = |e: std::io::Error| self.err(format!("{}: {e}", out_dir.display()));
        fs::create_dir_all(&out_dir).map_err(io)?;
        if fs::read_dir(&out_dir).map_err(io)?.next().is_some() {
            return Err(self.err(format!("{} is not empty", out_dir.display())));
        }
        let input = out_dir.join(format!("{r}.fa"));
        let mut buf = Vec::new();
        write_fasta(&mut buf, r, job.sequence).map_err(io)?;
        fs::write(&input, buf).map_err(io)?;
        Ok((out_dir, input))
    }
}

impl ReadSimulator for CommandAdapter {
    fn id(&self) -> &str {
        &self.def.id
    }

    fn simulate(&self, job: &HaploidJob<'_>) -> Result<SimReads> {
        let (out_dir, input) = self.prepare(job)?;
        let values = self.values(job, &out_dir, &input)?;
        let argv = self.render(&values)?;
        let outputs = self
            .def
            .outputs
            .as_ref()
            .ok_or_else(|| self.err("no [outputs]"))?;
        if outputs.interleaved {
            // Every shipped paired-end tool writes R1 and R2 files; tralala pairs mates by order
            // and checks their names. ponytail: no interleaved reader; upgrade: split by order.
            return Err(self.err("interleaved output is unsupported; list R1 and R2 files"));
        }
        let tool_version = self.version()?;
        let post_argv = self.render_post(&values)?;
        self.run(&argv, &out_dir, "tralala")?;
        for (i, a) in post_argv.iter().enumerate() {
            self.run(a, &out_dir, &format!("tralala.post{i}"))?;
        }
        let mut r1 = self.reads(&outputs.reads[0], &values)?;
        let mut r2 = outputs
            .reads
            .get(1)
            .map(|p| self.reads(p, &values))
            .transpose()?;
        if let Some(r2) = &r2 {
            self.check_mates(&r1, r2)?;
        }
        let mut origins = self.origins(&r1, &values, job.sequence.len() as u64)?;
        let determinism = self
            .def
            .seed
            .as_ref()
            .map_or(Determinism::None, |s| s.determinism);
        if determinism == Determinism::SortedExact {
            let mut order: Vec<usize> = (0..r1.len()).collect();
            order.sort_by(|&a, &b| r1[a].name.cmp(&r1[b].name));
            let pick = |v: &[FastqRecord]| order.iter().map(|&i| v[i].clone()).collect::<Vec<_>>();
            origins = order.iter().map(|&i| origins[i]).collect();
            r2 = r2.as_deref().map(pick);
            r1 = pick(&r1);
        }
        Ok(SimReads {
            r1,
            r2,
            origins,
            determinism,
            tool_version,
            argv,
            post_argv,
        })
    }
}

/// The quantity passed to the tool for a job over `len` bases, and the bases per read used when
/// it had to be converted (`None` = passed as requested). A read is a pair for paired adapters.
/// coverage = reads * bases / len; reads = ceil(coverage * len / bases), as `NativeBasic` counts.
#[expect(
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "coverage is checked finite and >= 0; counts and lengths fit f64 exactly below 2^53"
)]
pub(crate) fn tool_quantity(
    def: &AdapterDef,
    q: Quantity,
    len: usize,
) -> std::result::Result<(Quantity, Option<u64>), String> {
    let accepts = |k: &str| def.quantity.iter().any(|x| x == k);
    if matches!(q, Quantity::Coverage(_)) && accepts("coverage")
        || matches!(q, Quantity::Reads(_)) && accepts("reads")
    {
        return Ok((q, None));
    }
    // ponytail: uses the declared mean read length, so reads clipped at haplotype ends (long
    // reads on short amplicons) undershoot; upgrade: min(read_len, len) or a per-tool model.
    let not_accepted = format!("quantity {q:?} not accepted (accepts {:?})", def.quantity);
    let read_len = def
        .read_len_param
        .as_ref()
        .and_then(|k| def.params.get(k))
        .and_then(|v| v.parse::<u64>().ok())
        .ok_or_else(|| {
            format!(
                "{not_accepted}; to convert, set read_len_param to a params key holding the \
                 mean read length in bases"
            )
        })?;
    let paired = def.outputs.as_ref().is_some_and(|o| o.reads.len() == 2);
    let bases = read_len * if paired { 2 } else { 1 };
    if len == 0 {
        return Err(format!(
            "{not_accepted}; cannot convert for an empty haplotype"
        ));
    }
    let passed = match q {
        Quantity::Reads(n) => Quantity::Coverage(n as f64 * bases as f64 / len as f64),
        Quantity::Coverage(c) if c.is_finite() && c >= 0.0 => {
            Quantity::Reads((c * len as f64 / bases as f64).ceil() as u64)
        }
        Quantity::Coverage(c) => return Err(format!("invalid coverage {c}")),
    };
    Ok((passed, Some(bases)))
}

/// `*` matches any run of characters (including none); everything else is literal.
fn glob_match(pat: &str, name: &str) -> bool {
    let mut parts = pat.split('*');
    let first = parts.next().unwrap_or_default();
    let Some(mut rest) = name.strip_prefix(first) else {
        return false;
    };
    let mids: Vec<&str> = parts.collect();
    let Some((last, mids)) = mids.split_last() else {
        return rest.is_empty();
    };
    for m in mids {
        let Some(i) = rest.find(m) else { return false };
        rest = &rest[i + m.len()..];
    }
    rest.ends_with(last)
}

/// Files matching `pattern`, sorted. ponytail: `*` in the file name only, not in directories.
fn glob(pattern: &Path) -> std::io::Result<Vec<PathBuf>> {
    let name = pattern
        .file_name()
        .and_then(|n| n.to_str())
        .unwrap_or_default();
    if !name.contains('*') {
        return Ok(if pattern.is_file() {
            vec![pattern.to_path_buf()]
        } else {
            Vec::new()
        });
    }
    let dir = pattern.parent().unwrap_or(Path::new("."));
    let mut out = Vec::new();
    for entry in fs::read_dir(dir)? {
        let entry = entry?;
        if entry
            .file_name()
            .to_str()
            .is_some_and(|n| glob_match(name, n))
            && entry.file_type()?.is_file()
        {
            out.push(entry.path());
        }
    }
    out.sort();
    Ok(out)
}

/// Read origins from a PBSIM-style MAF: per `a` block, the first `s` line is the reference and
/// the second the read. Coordinates are 0-based on the reference `+` strand.
fn parse_maf(text: &str) -> std::result::Result<BTreeMap<String, (u64, u64, char)>, String> {
    let mut out = BTreeMap::new();
    let mut reference: Option<(u64, u64, char)> = None;
    for (i, line) in text.lines().enumerate() {
        let f: Vec<&str> = line.split_whitespace().collect();
        match f.first() {
            Some(&"a") => reference = None,
            Some(&"s") => {
                let bad = || format!("line {}: malformed MAF 's' line", i + 1);
                let num = |k: usize| f.get(k).and_then(|v| v.parse::<u64>().ok()).ok_or_else(bad);
                let (start, size, src) = (num(2)?, num(3)?, num(5)?);
                let strand = match f.get(4) {
                    Some(&"+") => '+',
                    Some(&"-") => '-',
                    _ => return Err(bad()),
                };
                match reference.take() {
                    None => {
                        // MAF '-' coordinates count from the end of the source.
                        let s = if strand == '-' {
                            src.checked_sub(start + size).ok_or_else(bad)?
                        } else {
                            start
                        };
                        reference = Some((s, s + size, strand));
                    }
                    Some((s, e, ref_strand)) => {
                        let read_strand = if strand == ref_strand { '+' } else { '-' };
                        out.insert(f[1].to_string(), (s, e, read_strand));
                    }
                }
            }
            _ => {}
        }
    }
    Ok(out)
}

/// `parse_maf` with every read placed.
fn maf_origins(text: &str) -> std::result::Result<BTreeMap<String, Origin>, String> {
    Ok(parse_maf(text)?
        .into_iter()
        .map(|(k, v)| (k, Some(v)))
        .collect())
}

/// A read name without a `/1` or `/2` mate suffix.
fn mate_key(name: &str) -> &str {
    name.strip_suffix("/1")
        .or_else(|| name.strip_suffix("/2"))
        .unwrap_or(name)
}

/// Template origins from a truth SAM (Mason, ART): primary records only (no 0x100/0x800); a
/// template spans its mates' reference extents and takes the strand of its first (or only) read;
/// an unmapped template (all mates 0x4) has no origin. POS is 1-based; reference length from the
/// CIGAR (M, D, N, =, X).
fn parse_sam(text: &str) -> std::result::Result<BTreeMap<String, Origin>, String> {
    let mut out: BTreeMap<String, Origin> = BTreeMap::new();
    let mut first_strand: BTreeMap<String, char> = BTreeMap::new();
    for (i, line) in text.lines().enumerate() {
        if line.starts_with('@') || line.is_empty() {
            continue;
        }
        let bad = |what: &str| format!("line {}: SAM {what}", i + 1);
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 11 {
            return Err(bad("record has fewer than 11 fields"));
        }
        let flag: u16 = f[1].parse().map_err(|_| bad("FLAG"))?;
        if flag & 0x900 != 0 {
            continue;
        }
        let name = mate_key(f[0]).to_string();
        let slot = out.entry(name.clone()).or_insert(None);
        if flag & 0x4 != 0 {
            continue;
        }
        let pos: u64 = f[3]
            .parse()
            .ok()
            .filter(|&p| p > 0)
            .ok_or_else(|| bad("POS"))?;
        let mut len = 0_u64;
        let mut num = 0_u64;
        for c in f[5].chars() {
            match c {
                '0'..='9' => num = num * 10 + u64::from(c as u8 - b'0'),
                'M' | 'D' | 'N' | '=' | 'X' => (len, num) = (len + num, 0),
                'I' | 'S' | 'H' | 'P' => num = 0,
                _ => return Err(bad("CIGAR")),
            }
        }
        let (start, end) = (pos - 1, pos - 1 + len);
        let strand = if flag & 0x10 != 0 { '-' } else { '+' };
        if flag & 0x80 == 0 {
            first_strand.insert(name.clone(), strand);
        }
        *slot = Some(match *slot {
            Some((lo, hi, st)) => (lo.min(start), hi.max(end), st),
            None => (start, end, strand),
        });
    }
    for (name, st) in first_strand {
        if let Some(Some(o)) = out.get_mut(&name) {
            o.2 = st;
        }
    }
    Ok(out)
}

/// The ZMW of a read name, `movie/zmw/...` -> `movie/zmw` (ccs `m/7/ccs`, subread `m/7/0`).
fn zmw(name: &str) -> std::result::Result<&str, String> {
    match name.rsplit_once('/') {
        Some((z, _)) if z.contains('/') => Ok(z),
        _ => Err(format!("read name {name:?} is not movie/zmw/...")),
    }
}

/// Per-ZMW template spans from per-subread MAF origins. All subreads of a ZMW must share one
/// span and strand, otherwise the consensus read's origin would be a guess.
fn zmw_spans(
    subreads: &BTreeMap<String, (u64, u64, char)>,
) -> std::result::Result<BTreeMap<String, (u64, u64, char)>, String> {
    let mut out = BTreeMap::new();
    for (name, o) in subreads {
        let z = zmw(name)?;
        if let Some(prev) = out.insert(z.to_string(), *o)
            && prev != *o
        {
            return Err(format!(
                "ZMW {z}: subreads disagree on the template ({prev:?} vs {o:?} at {name})"
            ));
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests;
