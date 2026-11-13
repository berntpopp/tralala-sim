//! `pcr-digest-snapshot/0`: PCR, then a restriction digest that destroys products carrying the
//! recognition site, then single-base extension on the survivors (MucOneUp
//! `analysis/snapshot_validator.py`).

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use super::{Target, revcomp};

#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Params {
    #[serde(default)]
    pub description: Option<String>,
    pub pcr: Pcr,
    pub digest: Digest,
    pub snapshot: Extension,
    pub validation: Validation,
}

#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Pcr {
    pub forward_primer: String,
    /// Searched as written unless `reverse_needs_rc` (MucOneUp semantics).
    pub reverse_primer: String,
    pub reverse_needs_rc: bool,
    pub max_products: usize,
    pub size_range: SizeRange,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SizeRange {
    pub min: usize,
    pub max: usize,
}

#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Digest {
    /// Label only; the site is `recognition_site`.
    pub enzyme: String,
    /// IUPAC; both strands are searched.
    pub recognition_site: String,
    /// Informational (MucOneUp does not read it either).
    #[serde(default)]
    pub expected_survivors: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Extension {
    pub primers: BTreeMap<String, String>,
    /// The extension primer used (key of `primers`).
    pub primary_primer: String,
    pub fluorophore_map: BTreeMap<char, Fluorophore>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Fluorophore {
    pub color: String,
    pub dye: String,
}

#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Validation {
    pub mutant_pattern: String,
    pub normal_pattern: String,
    /// The `color` that means the variant was detected.
    pub expected_mutant_fluorescence: String,
}

fn bases(s: &str, iupac: bool) -> bool {
    let ok: &[u8] = if iupac { b"ACGTRYSWKMBDHVN" } else { b"ACGT" };
    !s.is_empty() && s.bytes().all(|b| ok.contains(&b))
}

impl Params {
    pub(super) fn check(&self) -> Result<(), String> {
        let p = &self.pcr;
        for (k, s, iupac) in [
            ("pcr/forward_primer", &p.forward_primer, true),
            ("pcr/reverse_primer", &p.reverse_primer, true),
            (
                "digest/recognition_site",
                &self.digest.recognition_site,
                true,
            ),
            (
                "validation/mutant_pattern",
                &self.validation.mutant_pattern,
                false,
            ),
            (
                "validation/normal_pattern",
                &self.validation.normal_pattern,
                false,
            ),
        ] {
            if !bases(s, iupac) {
                return Err(format!("{k}: {s:?} is not upper-case DNA"));
            }
        }
        if let Some((k, s)) = self.snapshot.primers.iter().find(|(_, s)| !bases(s, true)) {
            return Err(format!("snapshot/primers/{k}: {s:?} is not upper-case DNA"));
        }
        if !self
            .snapshot
            .primers
            .contains_key(&self.snapshot.primary_primer)
        {
            return Err(format!(
                "snapshot/primary_primer: {:?} is not in primers",
                self.snapshot.primary_primer
            ));
        }
        let fm = &self.snapshot.fluorophore_map;
        if fm.is_empty() || !fm.keys().all(|c| "ACGT".contains(*c)) {
            return Err("snapshot/fluorophore_map: keys must be A, C, G or T".into());
        }
        if p.max_products == 0 || p.size_range.min > p.size_range.max {
            return Err("pcr: needs max_products >= 1 and size_range min <= max".into());
        }
        Ok(())
    }
}

/// Does IUPAC base `p` accept template base `t` (template `N` matches nothing)?
fn accepts(p: u8, t: u8) -> bool {
    let set: &[u8] = match p {
        b'R' => b"AG",
        b'Y' => b"CT",
        b'S' => b"CG",
        b'W' => b"AT",
        b'K' => b"GT",
        b'M' => b"AC",
        b'B' => b"CGT",
        b'D' => b"AGT",
        b'H' => b"ACT",
        b'V' => b"ACG",
        b'N' => b"ACGT",
        _ => return p == t,
    };
    set.contains(&t)
}

/// All (overlapping) start positions of IUPAC pattern `pat` in `t`.
fn sites(t: &[u8], pat: &[u8]) -> Vec<usize> {
    t.windows(pat.len())
        .enumerate()
        .filter(|(_, w)| w.iter().zip(pat).all(|(&b, &p)| accepts(p, b)))
        .map(|(i, _)| i)
        .collect()
}

/// Recognition sites on both strands (a palindromic site counts once).
#[must_use]
pub fn site_count(t: &[u8], site: &[u8]) -> usize {
    let rc = revcomp(site);
    sites(t, site).len() + if rc == site { 0 } else { sites(t, &rc).len() }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Kind {
    Mutant,
    Normal,
    Unknown,
}

/// One PCR product; coordinates on the haplotype as written.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Product {
    pub hap_start: usize,
    pub hap_end: usize,
    pub length: usize,
    pub kind: Kind,
    pub sites: usize,
    /// Single-base extension, survivors only.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub extension: Option<Extended>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Extended {
    pub binds: bool,
    /// `None` when the primer does not bind or ends at the amplicon end.
    pub next_base: Option<char>,
    pub fluorophore: Option<Fluorophore>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct HapResult {
    pub forward_sites: usize,
    pub reverse_sites: usize,
    pub non_specific: bool,
    /// Products in the size range, before the `max_products` cap.
    pub products_total: usize,
    pub truncated: bool,
    pub survivors: usize,
    pub digested: usize,
    pub detected: bool,
    pub products: Vec<Product>,
}

/// The (IUPAC) primer's first binding site on the amplicon as written, then the next base.
fn extend(amplicon: &[u8], primer: &[u8], e: &Extension) -> Extended {
    let at = sites(amplicon, primer).first().copied();
    let next = at
        .and_then(|i| amplicon.get(i + primer.len()))
        .map(|&b| char::from(b));
    Extended {
        binds: at.is_some(),
        next_base: next,
        fluorophore: next.and_then(|b| e.fluorophore_map.get(&b)).cloned(),
    }
}

/// Classify, digest and (if it survives) extend the product `seq[f..end)`.
fn product(p: &Params, t: &Target, f: usize, end: usize) -> Product {
    let amp = &t.seq[f..end];
    let has = |pat: &str| amp.windows(pat.len()).any(|w| w == pat.as_bytes());
    let kind = if has(&p.validation.mutant_pattern) {
        Kind::Mutant
    } else if has(&p.validation.normal_pattern) {
        Kind::Normal
    } else {
        Kind::Unknown
    };
    let sites = site_count(amp, p.digest.recognition_site.as_bytes());
    let primer = p.snapshot.primers[&p.snapshot.primary_primer].as_bytes();
    let (hap_start, hap_end) = t.hap_span(f, end);
    Product {
        hap_start,
        hap_end,
        length: end - f,
        kind,
        sites,
        extension: (sites == 0).then(|| extend(amp, primer, &p.snapshot)),
    }
}

/// PCR → digest → extension on one haplotype. Products are kept in template order and capped
/// at `max_products` (MucOneUp sorts mutant products first and then caps: finding A20).
#[must_use]
pub fn run(p: &Params, t: &Target) -> HapResult {
    let seq = &t.seq;
    let fwd_p = p.pcr.forward_primer.as_bytes();
    let rev_p = if p.pcr.reverse_needs_rc {
        revcomp(p.pcr.reverse_primer.as_bytes())
    } else {
        p.pcr.reverse_primer.as_bytes().to_vec()
    };
    let (fwd, rev) = (sites(seq, fwd_p), sites(seq, &rev_p));
    let (lo, hi) = (p.pcr.size_range.min, p.pcr.size_range.max);
    let mut products = Vec::new();
    let mut total = 0;
    for &f in &fwd {
        for &r in rev.iter().filter(|&&r| f < r) {
            let end = r + rev_p.len();
            if (lo..=hi).contains(&(end - f)) {
                total += 1;
                if products.len() < p.pcr.max_products {
                    products.push(product(p, t, f, end));
                }
            }
        }
    }
    let survivors = products.iter().filter(|x| x.sites == 0).count();
    let expected = &p.validation.expected_mutant_fluorescence;
    let detected = products
        .iter()
        .filter_map(|x| x.extension.as_ref())
        .any(|e| e.binds && e.fluorophore.as_ref().is_some_and(|f| &f.color == expected));
    HapResult {
        forward_sites: fwd.len(),
        reverse_sites: rev.len(),
        non_specific: fwd.len() > 1 || rev.len() > 1,
        products_total: total,
        truncated: total > products.len(),
        survivors,
        digested: products.len() - survivors,
        detected,
        products,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn params(max_products: usize) -> Params {
        serde_json::from_value(serde_json::json!({
            "pcr": {"forward_primer": "AAAC", "reverse_primer": "GTTT", "reverse_needs_rc": false,
                    "max_products": max_products, "size_range": {"min": 8, "max": 15}},
            "digest": {"enzyme": "x", "recognition_site": "GGNCC"},
            "snapshot": {"primers": {"p": "AAAC"}, "primary_primer": "p",
                         "fluorophore_map": {"G": {"color": "Blue", "dye": "d"}}},
            "validation": {"mutant_pattern": "CGGG", "normal_pattern": "CTTG",
                           "expected_mutant_fluorescence": "Blue"}
        }))
        .expect("params")
    }

    fn target(seq: &[u8]) -> Target {
        Target {
            seq: seq.to_vec(),
            repeat: (0, seq.len()),
            flipped: false,
        }
    }

    #[test]
    fn caps_in_template_order_not_mutant_first() {
        // A normal product (cut: GGACC) first, then a mutant one (no site).
        let t = target(b"AAACTTGGACCGTTTAAAACGGGGTTT");
        let r = run(&params(1), &t);
        assert_eq!((r.products_total, r.truncated), (2, true));
        assert_eq!(r.products.len(), 1);
        assert_eq!(r.products[0].kind, Kind::Normal);
        assert!(
            !r.detected,
            "MucOneUp keeps the mutant product first and detects"
        );
        let r = run(&params(5), &t);
        let counts = (r.products_total, r.truncated, r.survivors, r.digested);
        assert_eq!(counts, (2, false, 1, 1));
        assert!(r.detected);
        let ext = r.products[1].extension.as_ref().expect("survivor");
        assert_eq!((ext.binds, ext.next_base), (true, Some('G')));
    }

    #[test]
    fn degenerate_extension_primer_binds() {
        let mut p = params(5);
        p.snapshot.primers.insert("p".into(), "AARC".into());
        assert_eq!(p.check(), Ok(()));
        let r = run(&p, &target(b"AAACGGGGTTT"));
        let ext = r.products[0].extension.as_ref().expect("survivor");
        assert_eq!((ext.binds, ext.next_base), (true, Some('G')));
        p.snapshot.primers.insert("p".into(), "AAXC".into());
        assert!(p.check().is_err());
    }

    #[test]
    fn iupac_sites_both_strands() {
        assert_eq!(sites(b"ACGTNACGT", b"ANG"), vec![0, 5]);
        assert!(
            sites(b"ACGTNACGT", b"TNA").is_empty(),
            "template N matches nothing"
        );
        assert_eq!(site_count(b"GGACC", b"GGNCC"), 1); // palindrome counted once
        assert_eq!(site_count(b"GACTTTAAGTC", b"GACT"), 2); // forward + reverse strand
    }
}
