//! Parallel haplotype jobs for one adapter (issue #28).

use std::sync::atomic::{AtomicUsize, Ordering};

use tralala_core::adapter::{AdapterDef, HaploidJob, ReadSimulator, SimReads};
use tralala_core::rng::derive_seed;

use super::libjobs::Job;
use super::reads::RunCtx;

/// Run `jobs` on up to `run.threads` workers; results come back in job order, so output bytes
/// never depend on the thread count. `run.threads` is shared out: each job's tool gets
/// `threads / workers` (at least 1), and a `thread_sensitive` tool always gets 1.
///
/// ponytail: libraries and adapters still run one after another; upgrade: one pool over all.
pub(super) fn simulate_jobs(
    c: &RunCtx<'_>,
    def: &AdapterDef,
    sim: &dyn ReadSimulator,
    jobs: &[Job<'_>],
) -> Vec<tralala_core::Result<SimReads>> {
    let threads = c.cfg.run.threads.max(1) as usize;
    let workers = threads.min(jobs.len()).max(1);
    let sensitive = def.seed.as_ref().is_some_and(|s| s.thread_sensitive);
    let tool_threads = if sensitive {
        1
    } else {
        threads.div_euclid(workers).max(1)
    };
    let run = |job: &Job<'_>| {
        let mut path = format!("reads/{}/{}/{}", c.lib, c.adapter, job.asm.name);
        if let Some(k) = &job.key {
            path = format!("{path}/{k}");
        }
        let clean: String = job
            .asm
            .name
            .chars()
            .map(|ch| if matches!(ch, '/' | '\\') { '_' } else { ch })
            .collect();
        let record = match &job.key {
            Some(k) => format!("{clean}.{k}"),
            None => clean,
        };
        sim.simulate(&HaploidJob {
            record: &record,
            sequence: &job.asm.sequence[job.offset..job.offset + job.len],
            quantity: job.quantity,
            seed: derive_seed(c.cfg.run.seed, &path),
            threads: u32::try_from(tool_threads).unwrap_or(u32::MAX),
        })
    };
    let next = AtomicUsize::new(0);
    let mut done: Vec<(usize, tralala_core::Result<SimReads>)> = std::thread::scope(|s| {
        let pool: Vec<_> = (0..workers)
            .map(|_| {
                s.spawn(|| {
                    let mut mine = Vec::new();
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        let Some(job) = jobs.get(i) else { break mine };
                        mine.push((i, run(job)));
                    }
                })
            })
            .collect();
        // A panicking worker is a bug; re-raise it rather than lose its jobs.
        pool.into_iter()
            .flat_map(|h| h.join().unwrap_or_else(|p| std::panic::resume_unwind(p)))
            .collect()
    });
    done.sort_by_key(|(i, _)| *i);
    done.into_iter().map(|(_, r)| r).collect()
}

#[cfg(test)]
mod tests {
    use std::sync::atomic::AtomicU32;
    use std::time::Duration;

    use tralala_core::adapter::{Determinism, Quantity};
    use tralala_core::allele::Assembled;
    use tralala_core::config::RunConfig;

    use super::*;

    /// Sleeps longer for earlier jobs (so they finish last) and records peak concurrency.
    struct Slow {
        live: AtomicU32,
        peak: AtomicU32,
    }

    impl ReadSimulator for Slow {
        fn id(&self) -> &'static str {
            "slow"
        }
        fn simulate(&self, job: &HaploidJob<'_>) -> tralala_core::Result<SimReads> {
            let now = self.live.fetch_add(1, Ordering::SeqCst) + 1;
            self.peak.fetch_max(now, Ordering::SeqCst);
            let i: u64 = job.record.trim_start_matches('h').parse().unwrap_or(0);
            std::thread::sleep(Duration::from_millis(100 + 30 * (3 - i)));
            self.live.fetch_sub(1, Ordering::SeqCst);
            Ok(SimReads {
                r1: Vec::new(),
                r2: None,
                origins: Vec::new(),
                determinism: Determinism::Exact,
                tool_version: format!("{}:{}", job.record, job.threads),
                argv: Vec::new(),
                post_argv: Vec::new(),
            })
        }
    }

    #[test]
    fn jobs_overlap_and_come_back_in_order() {
        let toml = |threads: u32| {
            format!(
                "[run]\nseed = 1\nout_dir = \"x\"\nthreads = {threads}\n[reference.b]\nfasta = \"f\"\n\
                 [sample]\nbuild = \"b\"\nsex = \"XX\"\n[[locus]]\npack = \"p\"\n"
            )
        };
        let def = AdapterDef::from_toml(
            "id = \"slow\"\nplatform = \"illumina\"\nkind = \"native\"\nparams = { read_len = \"1\" }\n",
        )
        .expect("def");
        let asm: Vec<Assembled> = (0..4)
            .map(|i| Assembled {
                name: format!("h{i}"),
                sequence: b"ACGT".to_vec(),
                map: Vec::new(),
            })
            .collect();
        let jobs: Vec<Job<'_>> = asm
            .iter()
            .map(|a| Job {
                asm: std::borrow::Cow::Borrowed(a),
                offset: 0,
                len: 4,
                ref_offset: 0,
                quantity: Quantity::Reads(1),
                artefact: None,
                key: None,
                target: None,
                probes: Vec::new(),
            })
            .collect();
        for (threads, want_peak, tool) in [(1, 1, 1), (4, 4, 1), (8, 4, 2)] {
            let cfg = RunConfig::from_toml(&toml(threads)).expect("cfg");
            let c = RunCtx {
                cfg: &cfg,
                run8: "00000000",
                lib: 0,
                adapter: "slow",
            };
            let sim = Slow {
                live: AtomicU32::new(0),
                peak: AtomicU32::new(0),
            };
            let out: Vec<String> = simulate_jobs(&c, &def, &sim, &jobs)
                .into_iter()
                .map(|r| r.expect("ok").tool_version)
                .collect();
            let want: Vec<String> = (0..4).map(|i| format!("h{i}:{tool}")).collect();
            assert_eq!(out, want, "threads {threads}");
            assert_eq!(
                sim.peak.load(Ordering::SeqCst),
                want_peak,
                "threads {threads}"
            );
        }
    }
}
