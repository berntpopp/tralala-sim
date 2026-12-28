//! `tralala assay <pack.json> <run_dir> [module]`: run a pack's assay modules on a finished run.

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

use serde_json::{Value, json};
use tralala_core::assay::{Assay, Output, Target};
use tralala_core::pack::Pack;

fn read(path: &Path) -> Result<String, String> {
    fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))
}

/// Records of a FASTA file (name = first word of the header).
fn fasta(text: &str) -> BTreeMap<String, Vec<u8>> {
    let mut out = BTreeMap::new();
    let mut cur: Option<(String, Vec<u8>)> = None;
    for line in text.lines() {
        if let Some(h) = line.strip_prefix('>') {
            out.extend(cur.take());
            let name = h.split_whitespace().next().unwrap_or_default().to_owned();
            cur = Some((name, Vec::new()));
        } else if let Some((_, s)) = &mut cur {
            s.extend_from_slice(line.trim_end().as_bytes());
        }
    }
    out.extend(cur);
    out
}

fn safe_module_key(k: &str) -> bool {
    !k.is_empty() && k != "." && !k.contains("..") && !k.contains(['/', '\\'])
}

/// Run the pack's modules (or one, by key); write `run_dir/assay/<key>.json`; return summaries.
pub(crate) fn assay(pack: &Path, run: &Path, only: Option<&str>) -> Result<Vec<String>, String> {
    let (pack, _) =
        Pack::from_json(&read(pack)?).map_err(|e| format!("{}: {e}", pack.display()))?;
    let mut modules: Vec<(&String, Assay)> = Vec::new();
    for (k, m) in &pack.modules {
        if !safe_module_key(k) {
            return Err(format!("modules/{k:?}: unsafe module key"));
        }
        if only.is_none_or(|o| o == k) {
            modules.push((k, Assay::parse(m).map_err(|e| format!("modules/{k}: {e}"))?));
        }
    }
    if modules.is_empty() {
        let known: Vec<&str> = pack.modules.keys().map(String::as_str).collect();
        return Err(format!(
            "pack {} has no module {} (modules: {})",
            pack.id,
            only.unwrap_or("at all"),
            known.join(", ")
        ));
    }
    let (build, targets) = targets(&pack, run)?;
    let build = build.as_str();
    let dir = run.join("assay");
    fs::create_dir_all(&dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let mut lines = Vec::new();
    for (key, a) in modules {
        let res: BTreeMap<&str, Output> = targets
            .iter()
            .map(|(n, t)| (n.as_str(), a.run(t)))
            .collect();
        for (n, o) in &res {
            lines.push(format!("{key} {n}: {}", summary(o)));
        }
        let doc = json!({
            "module": pack.modules[key].module, "pack": pack.id, "build": build, "haplotypes": res,
        });
        let path = dir.join(format!("{key}.json"));
        let text = serde_json::to_string_pretty(&doc).map_err(|e| e.to_string())?;
        fs::write(&path, text + "\n").map_err(|e| format!("{}: {e}", path.display()))?;
        lines.push(format!("wrote {}", path.display()));
    }
    Ok(lines)
}

/// The run's build and every haplotype of the pack's locus, oriented for the assays.
fn targets(pack: &Pack, run: &Path) -> Result<(String, BTreeMap<String, Target>), String> {
    // ponytail: the build comes from truth.vcf's ##tralala_build line; upgrade: record it in truth.json
    let vcf = read(&run.join("truth.vcf"))?;
    let build = vcf
        .lines()
        .find_map(|l| l.strip_prefix("##tralala_build="))
        .ok_or("truth.vcf: no ##tralala_build header")?;
    let truth: Vec<Value> = serde_json::from_str(&read(&run.join("truth.json"))?)
        .map_err(|e| format!("truth.json: {e}"))?;
    let seqs = fasta(&read(&run.join("haplotypes.fa"))?);
    let mut targets = BTreeMap::new();
    for row in truth.iter().filter(|r| r["locus"] == pack.id.as_str()) {
        let name = row["haplotype"]
            .as_str()
            .ok_or("truth.json: haplotype without a name")?;
        let seq = seqs
            .get(name)
            .ok_or(format!("haplotypes.fa: no record {name}"))?;
        let units = || {
            row["map"]
                .as_array()
                .into_iter()
                .flatten()
                .filter(|m| m.get("segment").is_some())
        };
        let pos = |m: &Value, i: usize| m["hap"][i].as_u64().and_then(|v| usize::try_from(v).ok());
        let span = units()
            .filter_map(|m| pos(m, 0))
            .min()
            .zip(units().filter_map(|m| pos(m, 1)).max())
            .ok_or(format!("truth.json: {name} has no repeat units"))?;
        targets.insert(
            name.to_owned(),
            Target::new(pack, build, seq, span).map_err(|e| format!("{name}: {e}"))?,
        );
    }
    if targets.is_empty() {
        return Err(format!("truth.json: no haplotype of locus {}", pack.id));
    }
    Ok((build.to_owned(), targets))
}

fn summary(o: &Output) -> String {
    match o {
        Output::Orf(r) => {
            let best = r
                .orfs
                .iter()
                .map(|o| o.metrics.overall_score)
                .fold(0.0, f64::max);
            format!(
                "{} ORFs, max score {best:.3}, toxic {}",
                r.orfs.len(),
                r.toxic
            )
        }
        Output::Snapshot(m) => m
            .iter()
            .map(|(k, r)| {
                format!(
                    "{k}: {} products, {} survivors, detected {}",
                    r.products_total, r.survivors, r.detected
                )
            })
            .collect::<Vec<_>>()
            .join("; "),
    }
}

#[cfg(test)]
mod tests {
    use super::{assay, fasta, safe_module_key};
    use crate::io::tests::TempDir;

    #[test]
    fn fasta_records() {
        let r = fasta(">a desc\nAC\nGT\n>b\n\nTT\n");
        assert_eq!(r["a"], b"ACGT");
        assert_eq!(r["b"], b"TT");
        assert_eq!(r.len(), 2);
    }

    #[test]
    fn rejects_unsafe_module_keys() {
        let dir = TempDir::new("assay-key");
        let run = dir.0.join("run");
        std::fs::create_dir_all(&run).unwrap();
        let toy = include_str!("../../../fixtures/toy/toy.pack.json");
        let mut base: serde_json::Value = serde_json::from_str(toy).unwrap();
        base["provenance"]["/modules"] = serde_json::json!([{"source": "test"}]);
        for bad in ["../../pwned", "/tmp/pwned", "a/b", "a\\b", "..", ".", ""] {
            base["modules"] = serde_json::json!({
                bad: {
                    "module": "orf-motif-score/0",
                    "params": {
                        "consensus_motif": "KKK",
                        "identity_threshold": 0.8,
                        "expected_repeat_count": 3,
                        "key_residues": ["K"],
                        "weights": {"repeat": 0.6, "composition": 0.4},
                        "toxic_cutoff": 0.5,
                        "min_orf_aa": 10
                    }
                }
            });
            let pack = dir.0.join("pack.json");
            std::fs::write(&pack, base.to_string()).unwrap();
            assert!(!safe_module_key(bad), "safe_module_key({bad:?})");
            let err = assay(&pack, &run, None).unwrap_err();
            assert!(
                err.contains("modules (key)") || err.contains("unsafe module key"),
                "key {bad:?} -> {err}"
            );
        }
        assert!(safe_module_key("orf_score-1.0"));
        assert!(!dir.0.join("pwned.json").exists());
    }
}
