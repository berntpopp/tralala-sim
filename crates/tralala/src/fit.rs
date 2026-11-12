//! `tralala fit-transitions`: file I/O around [`tralala_core::fit`].

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use tralala_core::fit;
use tralala_core::pack::{Pack, Segment};

/// Parsed options of `fit-transitions`.
#[derive(Debug)]
pub(crate) struct Opts {
    pub pack: PathBuf,
    pub input: PathBuf,
    pub segment: Option<String>,
    pub sequences: bool,
    pub unique: bool,
    pub pseudocount: f64,
    pub write_pack: Option<PathBuf>,
}

fn read(p: &Path) -> Result<String, String> {
    std::fs::read_to_string(p).map_err(|e| format!("{}: {e}", p.display()))
}

/// Fit; returns (chain JSON for stdout, summary line for stderr).
pub(crate) fn run(o: &Opts) -> Result<(String, String), String> {
    let text = read(&o.pack)?;
    let (pack, _) = Pack::from_json(&text).map_err(|e| e.to_string())?;
    let repeats: Vec<&str> = pack
        .segments
        .iter()
        .filter(|s| matches!(s, Segment::Repeat { .. }))
        .map(Segment::id)
        .collect();
    // ponytail: top-level repeat segments only; upgrade: allele-class segments when a pack needs it.
    let segment = match (&o.segment, repeats.as_slice()) {
        (Some(s), _) if repeats.contains(&s.as_str()) => s.clone(),
        (Some(s), _) => return Err(format!("pack has no repeat segment {s:?} ({repeats:?})")),
        (None, [one]) => (*one).to_owned(),
        (None, _) => {
            return Err(format!(
                "pick one repeat segment with --segment ({repeats:?})"
            ));
        }
    };
    let mut chains = fit::parse(&read(&o.input)?, &pack.units, o.sequences)
        .map_err(|e| format!("{}: {e}", o.input.display()))?;
    if o.unique {
        let mut seen = BTreeSet::new();
        chains.retain(|c| seen.insert(c.clone()));
    }
    let f = fit::fit(&segment, &chains, o.pseudocount).map_err(|e| e.to_string())?;
    let chain = serde_json::to_value(&f.chain).map_err(|e| e.to_string())?;
    if let Some(out) = &o.write_pack {
        let mut doc: serde_json::Value = serde_json::from_str(&text).map_err(|e| e.to_string())?;
        let segs = doc["segments"]
            .as_array_mut()
            .ok_or("pack has no segments")?;
        for s in segs.iter_mut().filter(|s| s["id"] == segment.as_str()) {
            s["chain"] = chain.clone();
        }
        let patched = pack_json(&doc)?;
        Pack::from_json(&patched).map_err(|e| format!("patched pack: {e}"))?;
        std::fs::write(out, patched).map_err(|e| format!("{}: {e}", out.display()))?;
    }
    let summary = format!(
        "segment {segment}: {} alleles, {}-{} units, {} states, log-likelihood {:.6}",
        f.alleles,
        f.lengths.0,
        f.lengths.1,
        f.chain.transitions.len(),
        f.log_likelihood
    );
    Ok((pretty(&chain, b"  ")?, summary))
}

fn pretty(v: &serde_json::Value, indent: &[u8]) -> Result<String, String> {
    use serde::Serialize as _;
    let mut buf = Vec::new();
    let fmt = serde_json::ser::PrettyFormatter::with_indent(indent);
    v.serialize(&mut serde_json::Serializer::with_formatter(&mut buf, fmt))
        .map_err(|e| e.to_string())?;
    String::from_utf8(buf).map_err(|e| e.to_string())
}

/// The packs' on-disk style (Python `json.dumps(indent=1, sort_keys=True)`): one-space indent,
/// non-ASCII escaped as `\uXXXX`, trailing newline. Non-ASCII only occurs inside JSON strings.
fn pack_json(v: &serde_json::Value) -> Result<String, String> {
    let mut out = String::new();
    for c in pretty(v, b" ")?.chars() {
        if c.is_ascii() {
            out.push(c);
        } else {
            for u in c.encode_utf16(&mut [0; 2]) {
                let _ = write!(out, "\\u{u:04x}");
            }
        }
    }
    out.push('\n');
    Ok(out)
}
