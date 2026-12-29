//! `[sweep]`: run each child (`out_dir/sweep-NNNN/`) and write `out_dir/sweep.tsv`.
//!
//! Partitions `run.threads` across up to `min(kids.len(), threads)` concurrent children, giving
//! each child `max(1, threads / workers)` threads for both simulation and alignment so total
//! concurrency stays within `run.threads` while outputs stay byte-identical in child index order.

use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};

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
    let results = run_children(cfg.run.threads, kids, opts);
    let mut tsv = String::from("index");
    for k in cfg.sweep.keys() {
        let _ = write!(tsv, "\t{k}");
    }
    tsv.push_str("\tfingerprint\tout_dir\n");
    let mut warnings: Vec<String> = Vec::new();
    for (kid, res) in kids.iter().zip(results) {
        let name = format!("sweep-{:04}", kid.index);
        let (warn, fp) = res.map_err(ctx(&name))?;
        for w in warn {
            if !warnings.contains(&w) {
                warnings.push(w);
            }
        }
        append_row(&mut tsv, kid, &fp, &name);
    }
    fs::write(out.join("sweep.tsv"), tsv).map_err(ctx(out.display()))?;
    Ok((out, warnings))
}

type ChildRes = Res<(Vec<String>, String)>;

fn run_children(total_threads: u32, kids: &[Child], opts: &Opts) -> Vec<ChildRes> {
    let total = total_threads.max(1) as usize;
    let workers = kids.len().min(total).max(1);
    let child_threads = u32::try_from(total.div_euclid(workers).max(1)).unwrap_or(1);
    if workers <= 1 {
        return kids
            .iter()
            .map(|kid| run_one_child(kid, child_threads, opts))
            .collect();
    }
    let next = AtomicUsize::new(0);
    let mut done: Vec<(usize, ChildRes)> = std::thread::scope(|s| {
        let pool: Vec<_> = (0..workers)
            .map(|_| {
                s.spawn(|| {
                    let mut mine = Vec::new();
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        let Some(kid) = kids.get(i) else { break mine };
                        mine.push((i, run_one_child(kid, child_threads, opts)));
                    }
                })
            })
            .collect();
        pool.into_iter()
            .flat_map(|h| h.join().unwrap_or_else(|p| std::panic::resume_unwind(p)))
            .collect()
    });
    done.sort_by_key(|(i, _)| *i);
    done.into_iter().map(|(_, r)| r).collect()
}

fn run_one_child(kid: &Child, child_threads: u32, opts: &Opts) -> Res<(Vec<String>, String)> {
    let mut child_cfg = kid.config.clone();
    child_cfg.run.threads = child_threads.min(kid.config.run.threads.max(1));
    let (_, warn, fp) = simulate_one(&child_cfg, opts)?;
    Ok((warn, fp))
}

fn append_row(tsv: &mut String, kid: &Child, fp: &str, name: &str) {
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
