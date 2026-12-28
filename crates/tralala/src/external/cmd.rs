//! Shared runner for command templates (read-simulator adapters and aligners): placeholder
//! rendering, version probes and running one argv without a shell. Errors are plain messages;
//! callers attach their own context.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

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

    /// One token with its placeholders filled in a single pass; `None` if one is unset.
    pub(crate) fn render_token(
        token: &str,
        values: &BTreeMap<String, String>,
    ) -> Result<Option<String>, String> {
        let mut out = String::with_capacity(token.len());
        let mut rest = token;
        while let Some(open) = rest.find('{') {
            out.push_str(&rest[..open]);
            let after = &rest[open + 1..];
            let close = after
                .find('}')
                .ok_or_else(|| format!("unclosed '{{' in {token:?}"))?;
            let Some(v) = values.get(&after[..close]) else {
                return Ok(None);
            };
            out.push_str(v);
            rest = &after[close + 1..];
        }
        out.push_str(rest);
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
    /// the first non-empty line, and the probe must exit 0. Searches stdout first, then stderr.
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
        let stdout = String::from_utf8_lossy(&out.stdout);
        let stderr = String::from_utf8_lossy(&out.stderr);
        let pick = |s: &str| -> Option<String> {
            let mut ls = s.lines().map(str::trim).filter(|l| !l.is_empty());
            match line {
                Some(want) => ls.find(|l| l.contains(want)),
                None => ls.next().filter(|_| out.status.success()),
            }
            .map(String::from)
        };
        let found = pick(&stdout).or_else(|| pick(&stderr));
        found.ok_or_else(|| {
            let first = stdout
                .lines()
                .chain(stderr.lines())
                .map(str::trim)
                .find(|l| !l.is_empty())
                .unwrap_or("no output");
            format!(
                "version probe {} {args:?} failed ({}): {first}",
                exe.display(),
                out.status,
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn render_token_is_single_pass() {
        let values = BTreeMap::from([
            ("a".to_string(), "{b}".to_string()),
            ("b".to_string(), "expanded".to_string()),
        ]);
        assert_eq!(
            Cmd::render_token("{a}-{b}", &values).unwrap(),
            Some("{b}-expanded".to_string())
        );
        assert_eq!(Cmd::render_token("{missing}", &values).unwrap(), None);
        assert!(Cmd::render_token("{unclosed", &values).is_err());
    }

    #[test]
    fn version_falls_back_to_stderr_on_blank_or_unmatched_stdout() {
        let sh = Path::new("sh");
        let args = |script: &str| vec!["-c".to_string(), script.to_string()];
        // Whitespace-only stdout must fall back to stderr.
        let v = Cmd::version(sh, &args("printf '   \\n'; echo 'tool 1.2' >&2"), None).unwrap();
        assert_eq!(v, "tool 1.2");
        // Non-empty stdout without `line` must fall back to stderr when `line` is on stderr.
        let v = Cmd::version(
            sh,
            &args("echo 'banner'; echo 'Version: 3.4' >&2; exit 1"),
            Some("Version:"),
        )
        .unwrap();
        assert_eq!(v, "Version: 3.4");
    }
}
