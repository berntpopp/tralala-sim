//! `[sweep]`: dotted config path → values, expanded as a Cartesian product of child runs.
//!
//! Keys vary in sorted order with the last key fastest. Child `i` gets `run.seed =
//! derive_seed(seed, "sweep/{i}")` (unless the sweep sets `run.seed` itself) and
//! `run.out_dir = {out_dir}/sweep-{i:04}`. Each child goes back through the config parser, so a
//! swept value of the wrong type or an unknown key is an error.

use std::collections::BTreeMap;

use serde_json::Value;

use crate::config::RunConfig;
use crate::rng::derive_seed;

fn err(msg: impl std::fmt::Display) -> crate::Error {
    crate::Error::InvalidConfig(vec![format!("sweep: {msg}")])
}

/// Most child runs one `[sweep]` may expand to (the product is also overflow-checked: 64
/// two-value axes would wrap to 0, which reads as "no sweep").
pub const MAX_SWEEP: usize = 10_000;

/// One child run: its index, the swept `(path, value)` pairs, and its config (no `[sweep]`).
#[derive(Debug, Clone, PartialEq)]
pub struct Child {
    pub index: usize,
    pub point: Vec<(String, Value)>,
    pub config: RunConfig,
}

/// Set `path` (dot-separated; numeric parts index arrays, which must be long enough) to `value`.
/// Missing object keys are created.
fn set(root: &mut Value, path: &str, value: Value) -> crate::Result<()> {
    let mut cur = root;
    for part in path.split('.') {
        cur = match cur {
            Value::Array(a) => {
                let i: usize = part
                    .parse()
                    .map_err(|_| err(format!("{path}: {part:?} indexes an array")))?;
                let len = a.len();
                a.get_mut(i)
                    .ok_or_else(|| err(format!("{path}: index {i} past the {len} entries")))?
            }
            Value::Object(o) => o.entry(part).or_insert(Value::Null),
            Value::Null => {
                *cur = Value::Object(serde_json::Map::new());
                cur.as_object_mut()
                    .map(|o| o.entry(part).or_insert(Value::Null))
                    .ok_or_else(|| err(path))?
            }
            _ => return Err(err(format!("{path}: {part:?} is inside a scalar"))),
        };
    }
    *cur = value;
    Ok(())
}

/// The swept `(path, value)` pairs of child `index`: mixed radix, last key fastest.
fn point(sweep: &BTreeMap<String, Vec<Value>>, index: usize) -> Vec<(String, Value)> {
    let mut rest = index;
    let mut point: Vec<(String, Value)> = sweep
        .iter()
        .rev()
        .map(|(k, vals)| {
            let v = vals[rest % vals.len()].clone();
            rest /= vals.len();
            (k.clone(), v)
        })
        .collect();
    point.reverse();
    point
}

/// The child runs of `cfg`; empty when it has no `[sweep]`.
pub fn expand(cfg: &RunConfig) -> crate::Result<Vec<Child>> {
    if cfg.sweep.is_empty() {
        return Ok(Vec::new());
    }
    for (k, v) in &cfg.sweep {
        if v.is_empty() {
            return Err(err(format!("{k}: no values")));
        }
        if k == "run.out_dir" || k == "sweep" || k.starts_with("sweep.") {
            return Err(err(format!("{k} cannot be swept")));
        }
    }
    let total = cfg
        .sweep
        .values()
        .try_fold(1usize, |acc, v| acc.checked_mul(v.len()))
        .filter(|&n| n <= MAX_SWEEP)
        .ok_or_else(|| err(format!("expands to more than {MAX_SWEEP} runs")))?;
    let mut base = serde_json::to_value(cfg)?;
    if let Some(o) = base.as_object_mut() {
        o.remove("sweep");
    }
    (0..total)
        .map(|index| {
            let point = point(&cfg.sweep, index);
            let mut v = base.clone();
            set(
                &mut v,
                "run.seed",
                derive_seed(cfg.run.seed, &format!("sweep/{index}")).into(),
            )?;
            set(
                &mut v,
                "run.out_dir",
                format!("{}/sweep-{index:04}", cfg.run.out_dir).into(),
            )?;
            for (k, val) in &point {
                set(&mut v, k, val.clone())?;
            }
            let config: RunConfig =
                serde_json::from_value(v).map_err(|e| err(format!("child {index}: {e}")))?;
            if let Some(p) = config.problems().first() {
                return Err(err(format!("child {index}: {p}")));
            }
            Ok(Child {
                index,
                point,
                config,
            })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    const BASE: &str = r#"
[run]
seed = 9
out_dir = "o"
[reference.b]
fasta = "f"
[sample]
build = "b"
sex = "XX"
[[locus]]
pack = "p"
  [[locus.haplotype]]
  copy = 1
"#;

    fn cfg(sweep: &str) -> RunConfig {
        RunConfig::from_toml(&format!("{BASE}\n[sweep]\n{sweep}")).expect("config")
    }

    #[test]
    fn cartesian_last_key_fastest_with_derived_seeds() {
        let kids = expand(&cfg(
            "\"locus.0.haplotype.0.lengths.body\" = [10, 20]\n\"locus.0.flank_bp\" = [100, 200, 300]\n",
        ))
        .expect("expand");
        assert_eq!(kids.len(), 6);
        // Sorted keys: locus.0.flank_bp, then locus.0.haplotype.0.lengths.body (fastest).
        let flat: Vec<(u64, u32)> = kids
            .iter()
            .map(|k| {
                (
                    k.config.locus[0].flank_bp.unwrap(),
                    k.config.locus[0].haplotype[0].lengths["body"],
                )
            })
            .collect();
        assert_eq!(
            flat,
            [
                (100, 10),
                (100, 20),
                (200, 10),
                (200, 20),
                (300, 10),
                (300, 20)
            ]
        );
        assert_eq!(kids[3].config.run.out_dir, "o/sweep-0003");
        assert_eq!(kids[3].config.run.seed, derive_seed(9, "sweep/3"));
        assert_ne!(kids[0].config.run.seed, kids[1].config.run.seed);
        assert!(kids.iter().all(|k| k.config.sweep.is_empty()));
        assert_eq!(kids[5].point[0], ("locus.0.flank_bp".into(), 300.into()));
        assert_eq!(expand(&cfg("")).expect("none"), Vec::new());
    }

    #[test]
    fn swept_seed_wins_and_bad_sweeps_fail() {
        let kids = expand(&cfg("\"run.seed\" = [1, 2]\n")).expect("expand");
        assert_eq!((kids[0].config.run.seed, kids[1].config.run.seed), (1, 2));
        for bad in [
            "\"locus.0.flank_bp\" = []",
            "\"run.out_dir\" = [\"x\"]",
            "\"locus.3.flank_bp\" = [1]",
            "\"locus.0.flank_bp\" = [\"long\"]",
            "\"locus.0.nope\" = [1]",
            "\"run.seed.x\" = [1]",
            "\"run.threads\" = [0]",
        ] {
            assert!(expand(&cfg(bad)).is_err(), "{bad}");
        }
    }

    #[test]
    fn huge_sweeps_fail_instead_of_wrapping() {
        let axes = (0..64)
            .map(|i| format!("\"x.k{i}\" = [1, 2]"))
            .collect::<Vec<_>>()
            .join("\n");
        let e = expand(&cfg(&axes)).expect_err("2^64 runs");
        assert!(e.to_string().contains("more than"), "{e}");
    }
}
