//! `CommandAdapter`: runs an external read simulator described by an adapter TOML.
//!
//! argv is rendered from the job, the adapter definition and resolved paths only (never pack
//! data) and spawned without a shell. One job runs in its own empty directory.
#![allow(dead_code, reason = "wired into run.rs by the lead after merge")]

use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

use tralala_core::adapter::{
    AdapterDef, AdapterKind, Determinism, FastqRecord, HaploidJob, Quantity, ReadSimulator,
    SimReads, placeholders,
};
use tralala_core::{Error, Result};

use crate::io::{read_fastq, write_fasta};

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

    fn executable(&self) -> PathBuf {
        let exe = self.def.executable.as_deref().unwrap_or_default();
        if exe.contains('/') && Path::new(exe).is_relative() {
            self.adapter_dir.join(exe)
        } else {
            PathBuf::from(exe)
        }
    }

    /// Placeholder values for one job; unset quantities are simply absent.
    fn values(
        &self,
        job: &HaploidJob<'_>,
        out_dir: &Path,
        input: &Path,
    ) -> Result<BTreeMap<String, String>> {
        let accepts = |q: &str| self.def.quantity.iter().any(|x| x == q);
        let (key, value) = match job.quantity {
            Quantity::Coverage(c) if accepts("coverage") => ("coverage", c.to_string()),
            Quantity::Reads(n) if accepts("reads") => ("reads", n.to_string()),
            q => {
                return Err(self.err(format!(
                    "quantity {q:?} not accepted (accepts {:?})",
                    self.def.quantity
                )));
            }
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

    fn render_token(
        &self,
        token: &str,
        values: &BTreeMap<String, String>,
    ) -> Result<Option<String>> {
        let mut out = token.to_string();
        for name in placeholders(token).map_err(|e| self.err(e))? {
            let Some(v) = values.get(name) else {
                return Ok(None);
            };
            out = out.replace(&format!("{{{name}}}"), v);
        }
        Ok(Some(out))
    }

    fn run(&self, argv: &[String], out_dir: &Path) -> Result<()> {
        let io = |e: std::io::Error| self.err(format!("{}: {e}", argv[0]));
        let stderr_path = out_dir.join("tralala.stderr.log");
        let mut child = Command::new(&argv[0])
            .args(&argv[1..])
            .current_dir(out_dir)
            .stdin(Stdio::null())
            .stdout(File::create(out_dir.join("tralala.stdout.log")).map_err(io)?)
            .stderr(File::create(&stderr_path).map_err(io)?)
            .spawn()
            .map_err(io)?;
        let status = if self.def.timeout_s > 0 {
            // ponytail: poll try_wait every 50 ms; upgrade: a wait-with-timeout crate if it matters.
            let deadline = Instant::now() + Duration::from_secs(self.def.timeout_s);
            loop {
                if let Some(s) = child.try_wait().map_err(io)? {
                    break s;
                }
                if Instant::now() >= deadline {
                    let _ = child.kill();
                    let _ = child.wait();
                    return Err(self.err(format!("timed out after {} s", self.def.timeout_s)));
                }
                std::thread::sleep(Duration::from_millis(50));
            }
        } else {
            child.wait().map_err(io)?
        };
        if status.success() {
            return Ok(());
        }
        Err(self.err(format!(
            "{status}; stderr tail: {}",
            tail(&stderr_path, 2000)
        )))
    }

    fn version(&self) -> Result<String> {
        if self.def.version_cmd.is_empty() {
            return Ok("unknown".into());
        }
        let out = Command::new(self.executable())
            .args(&self.def.version_cmd)
            .stdin(Stdio::null())
            .output()
            .map_err(|e| self.err(format!("version probe: {e}")))?;
        let text = String::from_utf8_lossy(if out.stdout.is_empty() {
            &out.stderr
        } else {
            &out.stdout
        })
        .into_owned();
        Ok(text
            .lines()
            .map(str::trim)
            .find(|l| !l.is_empty())
            .unwrap_or("unknown")
            .to_string())
    }

    /// Files matching a rendered output pattern, sorted; plain text only.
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
        if let Some(gz) = files
            .iter()
            .find(|f| f.extension().is_some_and(|e| e == "gz"))
        {
            // ponytail: no gzip in v0.1; upgrade: flate2 + zlib-rs.
            return Err(self.err(format!(
                "{}: gzip output is unsupported in v0.1 (ponytail: plain text only)",
                gz.display()
            )));
        }
        Ok(files)
    }

    fn reads(&self, pattern: &str, values: &BTreeMap<String, String>) -> Result<Vec<FastqRecord>> {
        let mut out = Vec::new();
        for f in self.files(pattern, values)? {
            let file = File::open(&f).map_err(|e| self.err(format!("{}: {e}", f.display())))?;
            out.extend(
                read_fastq(BufReader::new(file))
                    .map_err(|e| self.err(format!("{}: {e}", f.display())))?,
            );
        }
        Ok(out)
    }

    fn origins(
        &self,
        r1: &[FastqRecord],
        values: &BTreeMap<String, String>,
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
            "maf" => {
                let truth = self.def.outputs.as_ref().and_then(|o| o.truth.as_deref());
                let truth = truth.ok_or_else(|| self.err("origin maf needs outputs.truth"))?;
                let mut map = BTreeMap::new();
                for f in self.files(truth, values)? {
                    let text = fs::read_to_string(&f)
                        .map_err(|e| self.err(format!("{}: {e}", f.display())))?;
                    map.extend(
                        parse_maf(&text).map_err(|e| self.err(format!("{}: {e}", f.display())))?,
                    );
                }
                r1.iter()
                    .map(|r| {
                        map.get(&r.name)
                            .copied()
                            .map(Some)
                            .ok_or_else(|| self.err(format!("read {} not in MAF", r.name)))
                    })
                    .collect()
            }
            k => Err(self.err(format!("origin kind {k:?} unsupported"))),
        }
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
            return Err(self.err("interleaved output is unsupported in v0.1"));
        }
        let tool_version = self.version()?;
        self.run(&argv, &out_dir)?;
        let mut r1 = self.reads(&outputs.reads[0], &values)?;
        let mut r2 = outputs
            .reads
            .get(1)
            .map(|p| self.reads(p, &values))
            .transpose()?;
        if r2.as_ref().is_some_and(|r2| r2.len() != r1.len()) {
            return Err(self.err("R1 and R2 have different read counts"));
        }
        let mut origins = self.origins(&r1, &values)?;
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
        })
    }
}

/// Last `max` bytes of a file, lossy UTF-8, trimmed.
fn tail(path: &Path, max: u64) -> String {
    let Ok(mut f) = File::open(path) else {
        return String::new();
    };
    let len = f.metadata().map_or(0, |m| m.len());
    let _ = f.seek(SeekFrom::Start(len.saturating_sub(max)));
    let mut buf = Vec::new();
    let _ = f.read_to_end(&mut buf);
    String::from_utf8_lossy(&buf).trim().to_string()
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::tests::TempDir;

    fn adapters_dir() -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../adapters")
    }

    fn fake(edit: impl Fn(&mut AdapterDef), work: &TempDir) -> CommandAdapter {
        let mut def = AdapterDef::from_toml(include_str!("../../../adapters/fake.toml")).unwrap();
        edit(&mut def);
        CommandAdapter::new(def, &adapters_dir(), &work.0).unwrap()
    }

    fn seq() -> Vec<u8> {
        (0..300u32)
            .map(|i| b"ACGT"[((i * 7 + i.div_euclid(5)) % 4) as usize])
            .collect()
    }

    fn job(seq: &[u8], quantity: Quantity) -> HaploidJob<'_> {
        HaploidJob {
            record: "hap1",
            sequence: seq,
            quantity,
            seed: 99,
            threads: 1,
        }
    }

    fn revcomp(s: &[u8]) -> Vec<u8> {
        s.iter()
            .rev()
            .map(|b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect()
    }

    #[test]
    fn render_drops_optional_pairs() {
        let work = TempDir::new("render");
        let a = fake(|_| {}, &work);
        let s = seq();
        let v = a
            .values(
                &job(&s, Quantity::Coverage(2.5)),
                Path::new("/o"),
                Path::new("/o/hap1.fa"),
            )
            .unwrap();
        let argv = a.render(&v).unwrap();
        assert!(
            argv[0].ends_with("adapters/../fixtures/fake-sim.sh"),
            "{argv:?}"
        );
        let expect = [
            "--input",
            "/o/hap1.fa",
            "--seed",
            "100",
            "--out",
            "/o",
            "--coverage",
            "2.5",
            "--len",
            "50",
        ];
        assert_eq!(&argv[1..], expect);
        let q = a
            .values(
                &job(&s, Quantity::Reads(3)),
                Path::new("/o"),
                Path::new("/o/h.fa"),
            )
            .unwrap();
        assert_eq!(
            a.render(&q).unwrap()[7..9],
            ["--reads".to_string(), "3".into()]
        );
        // A required placeholder that is unset is an error, not a silently dropped token.
        let strict = fake(|d| d.optional_pairs.clear(), &work);
        assert!(strict.render(&q).is_err());
        let cov_only = fake(|d| d.quantity = vec!["coverage".into()], &work);
        assert!(
            cov_only
                .values(
                    &job(&s, Quantity::Reads(3)),
                    Path::new("/o"),
                    Path::new("/o/h.fa")
                )
                .is_err()
        );
    }

    #[test]
    fn fake_sim_end_to_end() {
        let s = seq();
        let (w1, w2) = (TempDir::new("e2e1"), TempDir::new("e2e2"));
        let out = fake(|_| {}, &w1)
            .simulate(&job(&s, Quantity::Reads(8)))
            .unwrap();
        assert_eq!(out.r1.len(), 8);
        assert!(out.r2.is_none());
        assert_eq!(
            (out.determinism, out.tool_version.as_str()),
            (Determinism::Exact, "fake-sim 1.0")
        );
        for (r, o) in out.r1.iter().zip(&out.origins) {
            let (start, end, strand) = o.unwrap();
            let t = &s[usize::try_from(start).unwrap()..usize::try_from(end).unwrap()];
            assert_eq!(
                r.seq,
                if strand == '+' {
                    t.to_vec()
                } else {
                    revcomp(t)
                },
                "{}",
                r.name
            );
        }
        let again = fake(|_| {}, &w2)
            .simulate(&job(&s, Quantity::Reads(8)))
            .unwrap();
        assert_eq!((out.r1, out.origins), (again.r1, again.origins));
        // The job directory must be fresh: a second run into the same one is refused.
        assert!(
            fake(|_| {}, &w1)
                .simulate(&job(&s, Quantity::Reads(8)))
                .is_err()
        );
    }

    #[test]
    fn sorted_exact_sorts_by_name() {
        let s = seq();
        let w = TempDir::new("sorted");
        let a = fake(
            |d| d.seed.as_mut().unwrap().determinism = Determinism::SortedExact,
            &w,
        );
        let out = a.simulate(&job(&s, Quantity::Reads(12))).unwrap();
        let names: Vec<&str> = out.r1.iter().map(|r| r.name.as_str()).collect();
        assert!(names.is_sorted() && names.len() == 12, "{names:?}");
        assert!(
            names[0].starts_with("fake10:"),
            "byte order, not numeric: {names:?}"
        );
        let parsed: Vec<Origin> = out
            .r1
            .iter()
            .map(|r| a.def.origin.as_ref().unwrap().name_origin(&r.name).unwrap())
            .collect();
        assert_eq!(parsed, out.origins);
    }

    /// Turn the fake adapter into `sh -c <script>` with a gz output glob.
    fn sh(args: &'static [&'static str], timeout_s: u64) -> impl Fn(&mut AdapterDef) {
        move |d: &mut AdapterDef| {
            d.executable = Some("sh".into());
            d.version_cmd.clear();
            d.optional_pairs.clear();
            d.args = args.iter().map(|a| (*a).to_string()).collect();
            d.timeout_s = timeout_s;
            d.outputs.as_mut().unwrap().reads = vec!["{out_dir}/*.fq.gz".into()];
        }
    }

    #[test]
    fn failures_are_simulator_errors() {
        let s = seq();
        let w = TempDir::new("fail");
        let failing = fake(|d| d.args.push("--fail".into()), &w);
        let e = failing
            .simulate(&job(&s, Quantity::Reads(1)))
            .unwrap_err()
            .to_string();
        assert!(e.contains("failing on request"), "{e}");
        let gz = fake(sh(&["-c", "touch {out_dir}/x.fq.gz"], 0), &w);
        let e = gz
            .simulate(&HaploidJob {
                record: "g",
                ..job(&s, Quantity::Reads(1))
            })
            .unwrap_err()
            .to_string();
        assert!(e.contains("gzip output is unsupported"), "{e}");
        let slow = fake(sh(&["-c", "sleep 10"], 1), &w);
        let e = slow
            .simulate(&HaploidJob {
                record: "t",
                ..job(&s, Quantity::Reads(1))
            })
            .unwrap_err()
            .to_string();
        assert!(e.contains("timed out"), "{e}");
        let none = fake(sh(&["-c", "true"], 0), &w);
        let e = none
            .simulate(&HaploidJob {
                record: "n",
                ..job(&s, Quantity::Reads(1))
            })
            .unwrap_err()
            .to_string();
        assert!(e.contains("no output matches"), "{e}");
        assert!(
            fake(|_| {}, &w)
                .simulate(&HaploidJob {
                    record: "../x",
                    ..job(&s, Quantity::Reads(1))
                })
                .is_err()
        );
    }

    #[test]
    fn toy_run_config_parses() {
        let cfg = tralala_core::config::RunConfig::from_toml(include_str!(
            "../../../fixtures/toy/toy.run.toml"
        ))
        .unwrap();
        let tralala_core::config::Library::Wgs { adapters, .. } = &cfg.library[0] else {
            panic!("expected wgs library");
        };
        for id in adapters {
            let text = fs::read_to_string(adapters_dir().join(format!("{id}.toml"))).unwrap();
            assert_eq!(&AdapterDef::from_toml(&text).unwrap().id, id);
        }
    }

    #[test]
    fn globbing() {
        assert!(glob_match(
            "sim_*aligned_reads.fastq",
            "sim_aligned_reads.fastq"
        ));
        assert!(glob_match(
            "sim_*aligned_reads.fastq",
            "sim_unaligned_reads.fastq"
        ));
        assert!(glob_match("sim*.fq", "sim_0001.fq"));
        assert!(glob_match("a*b*c", "abc") && glob_match("a*b*c", "aXbYc"));
        assert!(!glob_match("sim*.fq", "sim_0001.fq.gz"));
        assert!(!glob_match("a*b*c", "acb"));
        assert!(glob_match("exact", "exact") && !glob_match("exact", "exact2"));
    }

    #[test]
    fn maf_origins() {
        let maf = "##maf version=1\n\
                   a\ns hap1 10 5 + 100 ACGTA\ns S1_1 0 5 + 5 ACGTA\n\n\
                   a\ns hap1 40 3 + 100 ACG\ns S1_2 0 3 - 3 ACG\n\n\
                   a\ns hap1 90 5 - 100 ACGTA\ns S1_3 0 5 + 5 ACGTA\n";
        let m = parse_maf(maf).unwrap();
        assert_eq!(m["S1_1"], (10, 15, '+'));
        assert_eq!(m["S1_2"], (40, 43, '-'));
        assert_eq!(m["S1_3"], (5, 10, '-'));
        assert!(parse_maf("a\ns hap1 x 5 + 100 A\n").is_err());
    }
}
