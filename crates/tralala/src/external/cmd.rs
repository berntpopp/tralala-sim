//! Shared runner for command templates (read-simulator adapters and aligners): placeholder
//! rendering, version probes and running one argv without a shell. Errors are plain messages;
//! callers attach their own context.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

use tralala_core::adapter::placeholders;

/// Where relative executables resolve, and the per-command timeout (0 = none).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Cmd<'a> {
    pub(crate) dir: &'a Path,
    pub(crate) timeout_s: u64,
}

impl Cmd<'_> {
    /// A relative path containing `/` resolves against `dir`; a bare name uses PATH.
    pub(crate) fn resolve(&self, exe: &str) -> PathBuf {
        if exe.contains('/') && Path::new(exe).is_relative() {
            self.dir.join(exe)
        } else {
            PathBuf::from(exe)
        }
    }

    /// One token with its placeholders filled; `None` if one is unset.
    pub(crate) fn render_token(
        token: &str,
        values: &BTreeMap<String, String>,
    ) -> Result<Option<String>, String> {
        let mut out = token.to_string();
        for name in placeholders(token)? {
            let Some(v) = values.get(name) else {
                return Ok(None);
            };
            out = out.replace(&format!("{{{name}}}"), v);
        }
        Ok(Some(out))
    }

    /// `argv[0]` resolved, every other token rendered; an unset placeholder is an error naming
    /// `what`.
    pub(crate) fn render_all(
        &self,
        cmd: &[String],
        values: &BTreeMap<String, String>,
        what: &str,
    ) -> Result<Vec<String>, String> {
        let mut a = vec![self.resolve(&cmd[0]).to_string_lossy().into_owned()];
        for token in &cmd[1..] {
            a.push(
                Self::render_token(token, values)?
                    .ok_or_else(|| format!("{what}: placeholder in {token:?} is unset"))?,
            );
        }
        Ok(a)
    }

    /// Run one command in `out_dir`; its output goes to `{log}.stdout.log` / `{log}.stderr.log`.
    /// `TMPDIR` is `out_dir/tralala.tmp`, so concurrent jobs never share scratch files (ccs
    /// names its temporary BAMs after the input, identical across jobs).
    pub(crate) fn run(&self, argv: &[String], out_dir: &Path, log: &str) -> Result<(), String> {
        let io = |e: std::io::Error| format!("{}: {e}", argv[0]);
        let stderr_path = out_dir.join(format!("{log}.stderr.log"));
        let tmp = out_dir.join("tralala.tmp");
        std::fs::create_dir_all(&tmp).map_err(|e| format!("{}: {e}", tmp.display()))?;
        let mut child = Command::new(&argv[0])
            .args(&argv[1..])
            .current_dir(out_dir)
            .env("TMPDIR", &tmp)
            .stdin(Stdio::null())
            .stdout(File::create(out_dir.join(format!("{log}.stdout.log"))).map_err(io)?)
            .stderr(File::create(&stderr_path).map_err(io)?)
            .spawn()
            .map_err(io)?;
        let status = if self.timeout_s > 0 {
            // ponytail: poll try_wait every 50 ms; upgrade: a wait-with-timeout crate if it matters.
            let deadline = Instant::now() + Duration::from_secs(self.timeout_s);
            loop {
                if let Some(s) = child.try_wait().map_err(io)? {
                    break s;
                }
                if Instant::now() >= deadline {
                    let _ = child.kill();
                    let _ = child.wait();
                    return Err(format!("timed out after {} s", self.timeout_s));
                }
                std::thread::sleep(Duration::from_millis(50));
            }
        } else {
            child.wait().map_err(io)?
        };
        if status.success() {
            return Ok(());
        }
        Err(format!(
            "{}: {status}; stderr tail: {}",
            argv[0],
            tail(&stderr_path, 2000)
        ))
    }

    /// Run `exe args` and return a version line: with `line`, the first output line containing
    /// it (exit status ignored: for tools whose only version output is their usage); without,
    /// the first non-empty line, and the probe must exit 0. Stdout is read, else stderr.
    pub(crate) fn version(
        exe: &Path,
        args: &[String],
        line: Option<&str>,
    ) -> Result<String, String> {
        let out = Command::new(exe)
            .args(args)
            .stdin(Stdio::null())
            .output()
            .map_err(|e| format!("version probe {}: {e}", exe.display()))?;
        let text = String::from_utf8_lossy(if out.stdout.is_empty() {
            &out.stderr
        } else {
            &out.stdout
        })
        .into_owned();
        let mut lines = text.lines().map(str::trim).filter(|l| !l.is_empty());
        let found = match line {
            Some(want) => lines.find(|l| l.contains(want)),
            None => lines.next().filter(|_| out.status.success()),
        };
        found.map(String::from).ok_or_else(|| {
            format!(
                "version probe {} {args:?} failed ({}): {}",
                exe.display(),
                out.status,
                text.lines()
                    .find(|l| !l.trim().is_empty())
                    .unwrap_or("no output")
            )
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
