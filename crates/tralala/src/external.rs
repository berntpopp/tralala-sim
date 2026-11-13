//! `CommandAdapter`: runs an external read simulator described by an adapter TOML.
//!
//! argv is rendered from the job, the adapter definition and resolved paths only (never pack
//! data) and spawned without a shell. One job runs in its own empty directory.

use std::collections::BTreeMap;
use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

use flate2::read::MultiGzDecoder;
use tralala_core::adapter::{
    AdapterDef, AdapterKind, Determinism, FastqRecord, HaploidJob, Quantity, ReadSimulator,
    SimReads, SimTemplates, TemplateJob, nanosim_origin,
};
use tralala_core::{Error, Result};

use crate::io::{read_fastq, write_fasta};

mod cmd;
mod origins;
pub(crate) use cmd::Cmd;
use origins::{
    Origin, RecordOrigin, maf_records, map_template_span, mate_key, parse_sam_records, revcomp,
    template_index, zmw, zmw_spans,
};
#[cfg(test)]
use origins::{parse_maf, parse_sam};

/// A `kind = "command"` adapter bound to a working directory.
#[derive(Debug, Clone)]
pub(crate) struct CommandAdapter {
    def: AdapterDef,
    /// Directory of the adapter TOML; a relative executable containing `/` resolves against it.
    adapter_dir: PathBuf,
    /// Each job runs in `work_dir/{record}`, which must not exist or be empty.
    work_dir: PathBuf,
    version: OnceLock<std::result::Result<String, String>>,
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
            version: OnceLock::new(),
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

    fn base_values(
        &self,
        seed: u64,
        threads: u32,
        out_dir: &Path,
        input: &Path,
    ) -> Result<BTreeMap<String, String>> {
        let path = |p: &Path| {
            p.to_str()
                .map(String::from)
                .ok_or_else(|| self.err("non-UTF-8 path"))
        };
        let mut v = BTreeMap::from([
            ("input".to_string(), path(input)?),
            ("out_dir".into(), path(out_dir)?),
            ("prefix".into(), path(&out_dir.join("sim"))?),
            ("seed".into(), self.def.map_seed(seed).to_string()),
            ("threads".into(), threads.to_string()),
        ]);
        v.extend(
            self.def
                .params
                .iter()
                .map(|(k, val)| (format!("param.{k}"), val.clone())),
        );
        Ok(v)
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
        let mut v = self.base_values(job.seed, job.threads, out_dir, input)?;
        v.insert(key.into(), value);
        Ok(v)
    }

    /// Full argv (`argv[0]` = executable). Unset tokens drop with their flag if listed in
    /// `optional_pairs`, otherwise they are an error.
    fn render_args(
        &self,
        tokens: &[String],
        values: &BTreeMap<String, String>,
    ) -> Result<Vec<String>> {
        let mut argv = vec![self.executable().to_string_lossy().into_owned()];
        for (i, token) in tokens.iter().enumerate() {
            if let Some(t) = self.render_token(token, values)? {
                argv.push(t);
                continue;
            }
            let flag = i.checked_sub(1).map(|j| &tokens[j]);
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

    fn render(&self, values: &BTreeMap<String, String>) -> Result<Vec<String>> {
        self.render_args(&self.def.args, values)
    }

    fn render_posts(
        &self,
        posts: &[Vec<String>],
        values: &BTreeMap<String, String>,
    ) -> Result<Vec<Vec<String>>> {
        let c = self.cmd();
        (posts.iter().enumerate())
            .map(|(i, cmd)| {
                c.render_all(cmd, values, &format!("post[{i}]"))
                    .map_err(|e| self.err(e))
            })
            .collect()
    }

    /// The `post` commands as they will run (`argv[0]` resolved like `executable`).
    fn render_post(&self, values: &BTreeMap<String, String>) -> Result<Vec<Vec<String>>> {
        self.render_posts(&self.def.post, values)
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

    /// First non-empty output line of `version_cmd`, cached across jobs. An empty `version_cmd`
    /// declares that the tool has no version flag (recorded as "unknown"); a probe that fails is a
    /// hard error.
    fn version(&self) -> Result<String> {
        if self.def.version_cmd.is_empty() {
            return Ok("unknown".into());
        }
        self.version
            .get_or_init(|| {
                Cmd::version(&self.executable(), &self.def.version_cmd, None).map_err(|e| {
                    format!("{e}; set version_cmd = [] if the tool has no version flag")
                })
            })
            .clone()
            .map_err(|e| self.err(e))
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

    fn truth_records(
        &self,
        r1: &[FastqRecord],
        truth: Option<&str>,
        values: &BTreeMap<String, String>,
    ) -> Result<Vec<RecordOrigin>> {
        let spec = self
            .def
            .origin
            .as_ref()
            .ok_or_else(|| self.err("no [origin]"))?;
        let truth = truth.ok_or_else(|| self.err("this origin needs outputs.truth"))?;
        let parse = if spec.kind == "sam" {
            parse_sam_records
        } else {
            maf_records
        };
        let mut map = BTreeMap::new();
        for f in self.files(truth, values)? {
            let text = String::from_utf8(self.read_output(&f)?)
                .map_err(|e| self.err(format!("{}: {e}", f.display())))?;
            map.extend(parse(&text).map_err(|e| self.err(format!("{}: {e}", f.display())))?);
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
                map.get(key)
                    .cloned()
                    .ok_or_else(|| self.err(format!("read {} not in the truth file", r.name)))
            })
            .collect()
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
                Ok(self
                    .truth_records(r1, truth, values)?
                    .into_iter()
                    .map(|v| v.map(|(_, s, e, st)| (s, e, st)))
                    .collect())
            }
            k => Err(self.err(format!("origin kind {k:?} unsupported"))),
        }
    }

    /// R1 and R2 pair by position; counts must match and names agree up to a /1, /2 suffix.
    fn check_mates(&self, r1: &[FastqRecord], r2: &[FastqRecord]) -> Result<()> {
        if r2.len() != r1.len() {
            return Err(self.err("R1 and R2 have different read counts"));
        }
        if let Some((i, (a, b))) = r1
            .iter()
            .zip(r2)
            .enumerate()
            .find(|(_, (a, b))| mate_key(&a.name) != mate_key(&b.name))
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

    fn collect_fastq(
        &self,
        patterns: &[String],
        values: &BTreeMap<String, String>,
    ) -> Result<(Vec<FastqRecord>, Option<Vec<FastqRecord>>)> {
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
        let r1 = self.reads(&patterns[0], values)?;
        let r2 = patterns.get(1).map(|p| self.reads(p, values)).transpose()?;
        if let Some(r2) = &r2 {
            self.check_mates(&r1, r2)?;
        }
        Ok((r1, r2))
    }

    fn create_job_dir(&self, r: &str) -> Result<(PathBuf, PathBuf)> {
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
        Ok((out_dir.clone(), out_dir.join(format!("{r}.fa"))))
    }

    /// Fresh `work_dir/{record}` with the haplotype written as `{record}.fa`.
    fn prepare(&self, job: &HaploidJob<'_>) -> Result<(PathBuf, PathBuf)> {
        let (out_dir, input) = self.create_job_dir(job.record)?;
        let io = |e: std::io::Error| self.err(format!("{}: {e}", out_dir.display()));
        let mut buf = Vec::new();
        write_fasta(&mut buf, job.record, job.sequence).map_err(io)?;
        fs::write(&input, buf).map_err(io)?;
        Ok((out_dir, input))
    }

    /// Fresh `work_dir/{record}` with multi-record templates `t0`, `t1`, ... in `{record}.fa`
    /// (`'-'` templates reverse-complemented).
    fn prepare_templates(
        &self,
        job: &TemplateJob<'_>,
        strands: &[char],
    ) -> Result<(PathBuf, PathBuf)> {
        let (out_dir, input) = self.create_job_dir(job.record)?;
        let io = |e: std::io::Error| self.err(format!("{}: {e}", out_dir.display()));
        let mut buf = Vec::new();
        for (i, (&seq, &st)) in job.templates.iter().zip(strands).enumerate() {
            if seq.is_empty() {
                return Err(self.err(format!("template t{i} in {} is empty", job.record)));
            }
            if st == '-' {
                write_fasta(&mut buf, &format!("t{i}"), &revcomp(seq)).map_err(io)?;
            } else {
                write_fasta(&mut buf, &format!("t{i}"), seq).map_err(io)?;
            }
        }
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
        let tool_version = self.version()?;
        let post_argv = self.render_post(&values)?;
        self.run(&argv, &out_dir, "tralala")?;
        for (i, a) in post_argv.iter().enumerate() {
            self.run(a, &out_dir, &format!("tralala.post{i}"))?;
        }
        let (mut r1, mut r2) = self.collect_fastq(&outputs.reads, &values)?;
        let mut origins = self.origins(&r1, &values, job.sequence.len() as u64)?;
        let determinism = self
            .def
            .seed
            .as_ref()
            .map_or(Determinism::None, |s| s.determinism);
        if determinism == Determinism::SortedExact {
            let mut empty = Vec::new();
            sort_by_name(&mut r1, &mut r2, &mut origins, &mut empty);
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

    fn simulate_templates(&self, job: &TemplateJob<'_>) -> Result<SimTemplates> {
        let tpl = self.def.template.as_ref().ok_or_else(|| {
            self.err("adapter has no [template] section and cannot map reads back to templates")
        })?;
        let outputs = self
            .def
            .outputs
            .as_ref()
            .ok_or_else(|| self.err("no [outputs]"))?;
        let determinism = self
            .def
            .seed
            .as_ref()
            .map_or(Determinism::None, |s| s.determinism);
        let tool_version = self.version()?;
        if job.templates.is_empty() {
            return Ok(empty_templates(determinism, tool_version));
        }
        let mut rng = tralala_core::rng::Stream::new(job.seed, "template_strand");
        let strands: Vec<char> = (0..job.templates.len())
            .map(|_| if rng.below(2) == 0 { '+' } else { '-' })
            .collect();
        let (out_dir, input) = self.prepare_templates(job, &strands)?;
        let values = self.base_values(job.seed, job.threads, &out_dir, &input)?;
        let argv = self.render_args(&tpl.args, &values)?;
        let post_argv = self.render_posts(&tpl.post, &values)?;
        self.run(&argv, &out_dir, "tralala")?;
        for (i, a) in post_argv.iter().enumerate() {
            self.run(a, &out_dir, &format!("tralala.post{i}"))?;
        }
        let read_pats = if tpl.reads.is_empty() {
            &outputs.reads
        } else {
            &tpl.reads
        };
        let (mut r1, mut r2) = self.collect_fastq(read_pats, &values)?;
        let truth = tpl.truth.as_deref().or(outputs.truth.as_deref());
        let recs = self.truth_records(&r1, truth, &values)?;
        let (mut origins, mut templates) =
            self.map_template_reads(&r1, recs, job.templates, &strands)?;
        if determinism == Determinism::SortedExact {
            sort_by_name(&mut r1, &mut r2, &mut origins, &mut templates);
        }
        Ok(SimTemplates {
            reads: SimReads {
                r1,
                r2,
                origins,
                determinism,
                tool_version,
                argv,
                post_argv,
            },
            templates,
        })
    }
}

impl CommandAdapter {
    fn map_template_reads(
        &self,
        r1: &[FastqRecord],
        recs: Vec<RecordOrigin>,
        tpls: &[&[u8]],
        strands: &[char],
    ) -> Result<(Vec<Origin>, Vec<usize>)> {
        let (mut origins, mut templates) =
            (Vec::with_capacity(r1.len()), Vec::with_capacity(r1.len()));
        for (r, rec) in r1.iter().zip(recs) {
            let (rname, s, e, st) =
                rec.ok_or_else(|| self.err(format!("read {} is unmapped in truth file", r.name)))?;
            let idx = template_index(&rname, tpls.len(), &r.name).map_err(|e| self.err(e))?;
            let span = map_template_span((s, e, st), tpls[idx].len() as u64, strands[idx], &r.name)
                .map_err(|e| self.err(e))?;
            origins.push(Some(span));
            templates.push(idx);
        }
        Ok((origins, templates))
    }
}

const fn empty_templates(determinism: Determinism, tool_version: String) -> SimTemplates {
    SimTemplates {
        reads: SimReads {
            r1: Vec::new(),
            r2: None,
            origins: Vec::new(),
            determinism,
            tool_version,
            argv: Vec::new(),
            post_argv: Vec::new(),
        },
        templates: Vec::new(),
    }
}

fn sort_by_name(
    r1: &mut Vec<FastqRecord>,
    r2: &mut Option<Vec<FastqRecord>>,
    origins: &mut Vec<Origin>,
    templates: &mut Vec<usize>,
) {
    let mut order: Vec<usize> = (0..r1.len()).collect();
    order.sort_by(|&a, &b| r1[a].name.cmp(&r1[b].name));
    let pick = |v: &[FastqRecord]| order.iter().map(|&i| v[i].clone()).collect::<Vec<_>>();
    *origins = order.iter().map(|&i| origins[i]).collect();
    if !templates.is_empty() {
        *templates = order.iter().map(|&i| templates[i]).collect();
    }
    *r2 = r2.as_deref().map(pick);
    *r1 = pick(r1);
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
    // A read cannot be longer than its haplotype: long reads on a short amplicon are clipped to it,
    // so converting with the declared mean alone overshoots the read count by mean/len.
    // ponytail: reads that start near a haplotype end are clipped too (len a few times the read
    // length still overshoots a little); upgrade: the expected clipped length under the length model.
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
    if len == 0 {
        return Err(format!(
            "{not_accepted}; cannot convert for an empty haplotype"
        ));
    }
    let paired = def.outputs.as_ref().is_some_and(|o| o.reads.len() == 2);
    let bases = read_len.min(len as u64) * if paired { 2 } else { 1 };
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

#[cfg(test)]
mod tests;
