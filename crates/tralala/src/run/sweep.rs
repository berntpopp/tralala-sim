//! `[sweep]`: run each child (`out_dir/sweep-NNNN/`) and write `out_dir/sweep.tsv`.
//!
//! ponytail: children run one after another (each uses `run.threads` itself); upgrade: a pool.

use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;

use serde_json::Value;
use tralala_core::config::RunConfig;
use tralala_core::sweep::Child;

use super::{Opts, Res, ctx, simulate_one};

pub(super) fn run(cfg: &RunConfig, kids: &[Child], opts: &Opts) -> Res<(PathBuf, Vec<String>)> {
    let out = PathBuf::from(&cfg.run.out_dir);
    if fs::read_dir(&out).is_ok_and(|mut d| d.next().is_some()) && !opts.force {
        return Err(format!(
            "{}: output directory is not empty (use --force)",
            out.display()
        ));
    }
    fs::create_dir_all(&out).map_err(ctx(out.display()))?;
    let mut tsv = String::from("index");
    for k in cfg.sweep.keys() {
        let _ = write!(tsv, "\t{k}");
    }
    tsv.push_str("\tfingerprint\tout_dir\n");
    let mut warnings: Vec<String> = Vec::new();
    for kid in kids {
        let name = format!("sweep-{:04}", kid.index);
        let (_, warn, fp) = simulate_one(&kid.config, opts).map_err(ctx(&name))?;
        for w in warn {
            if !warnings.contains(&w) {
                warnings.push(w);
            }
        }
        let _ = write!(tsv, "{}", kid.index);
        for (_, v) in &kid.point {
            match v {
                Value::String(s) => {
                    let _ = write!(tsv, "\t{s}");
                }
                other => {
                    let _ = write!(tsv, "\t{other}");
                }
            }
        }
        let _ = writeln!(tsv, "\t{fp}\t{name}");
    }
    fs::write(out.join("sweep.tsv"), tsv).map_err(ctx(out.display()))?;
    Ok((out, warnings))
}
