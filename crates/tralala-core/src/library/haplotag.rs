//! Haplotagged long reads: the `HP:i` tag a phasing tool (whatshap haplotag) puts on reads of a phased sample.

use serde::{Deserialize, Serialize};

use crate::rng::Stream;

/// Library `haplotag`: aligned records get `HP:i:1` / `HP:i:2` from the simulated chromosome copy (`c1` / `c2`). An
/// `untagged` share of reads gets no tag and a `wrong` share gets the other copy's. Background haplotypes have no copy
/// and get a random one at the same rates; their `background_alleles` copies (`background{k}.c1.1`) keep their copy.
/// Paralog and off-target reads (sampled from another locus) get a random HP
/// with half of them untagged, as phasing against the wrong SNVs gives.
/// ponytail: one phase block per contig and per-read draws, ignoring where het SNVs (and so tags) are missing; upgrade:
/// tags from the simulated SNVs a read covers, with block switches.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Haplotag {
    pub untagged: f64,
    pub wrong: f64,
}

/// Untagged share of paralog and off-target reads.
const FOREIGN_UNTAGGED: f64 = 0.5;

impl Haplotag {
    /// Config problems: `untagged` in [0, 1], `wrong` in [0, 0.5].
    #[must_use]
    pub fn check(&self) -> Vec<String> {
        let mut p = Vec::new();
        if !(0.0..=1.0).contains(&self.untagged) {
            p.push(format!(
                "haplotag.untagged {} must be in [0, 1]",
                self.untagged
            ));
        }
        if !(0.0..=0.5).contains(&self.wrong) {
            p.push(format!("haplotag.wrong {} must be in [0, 0.5]", self.wrong));
        }
        p
    }

    /// The HP of a read from manifest haplotype `hap` (`{pack}.c{n}.{k}`, `background{k}[.c{n}.1]`, `{pack}.paralog{k}`) and
    /// `molecule` (`off_target` is foreign; other molecules keep their parent's copy), or `None` for untagged.
    pub fn hp(&self, hap: &str, molecule: Option<&str>, rng: &mut Stream) -> Option<u8> {
        let copy = if molecule == Some("off_target") {
            None
        } else {
            let mut parts = hap.rsplit('.');
            let comp_ok = parts
                .next()
                .is_some_and(|s| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit()));
            parts
                .next()
                .filter(|_| comp_ok)
                .and_then(|s| s.strip_prefix('c'))
                .and_then(|n| n.parse::<u8>().ok())
                .filter(|&n| n >= 1)
        };
        let foreign = molecule == Some("off_target") || (copy.is_none() && !is_background(hap));
        let untagged = if foreign {
            FOREIGN_UNTAGGED
        } else {
            self.untagged
        };
        if rng.unit_f64() < untagged {
            return None;
        }
        match copy {
            Some(c @ (1 | 2)) if rng.unit_f64() < self.wrong => Some(3 - c),
            Some(c) if c > 2 && rng.unit_f64() < self.wrong => {
                Some(1 + u8::from(rng.unit_f64() < 0.5))
            }
            Some(c) => Some(c),
            None => Some(1 + u8::from(rng.unit_f64() < 0.5)),
        }
    }
}

/// `background{k}`: a genome background interval of the library.
fn is_background(hap: &str) -> bool {
    hap.strip_prefix("background")
        .is_some_and(|k| !k.is_empty() && k.bytes().all(|b| b.is_ascii_digit()))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn shares(t: Haplotag, hap: &str, molecule: Option<&str>) -> [f64; 3] {
        let mut n = [0_u32; 3];
        for i in 0..20_000 {
            let hp = t.hp(hap, molecule, &mut Stream::new(i, "hp"));
            n[hp.map_or(0, usize::from)] += 1;
        }
        n.map(|k| f64::from(k) / 20_000.0)
    }

    #[test]
    fn copies_backgrounds_and_foreign_reads() {
        let t = Haplotag {
            untagged: 0.07,
            wrong: 0.015,
        };
        let near = |a: f64, b: f64| (a - b).abs() < 0.01;
        let [u, h1, h2] = shares(t, "HD_HTT.c1.1", None);
        assert!(
            near(u, 0.07) && near(h2, 0.93 * 0.015) && near(h1, 0.93 * 0.985),
            "{u} {h1} {h2}"
        );
        let [u, h1, h2] = shares(t, "HD_HTT.c2.3", Some("stutter:+1:cag:0"));
        assert!(
            near(u, 0.07) && near(h1, 0.93 * 0.015) && near(h2, 0.93 * 0.985),
            "{u} {h1} {h2}"
        );
        // `background_alleles` copies are tagged by copy like locus haplotypes
        let [u, h1, h2] = shares(t, "background4.c2.1", None);
        assert!(
            near(u, 0.07) && near(h1, 0.93 * 0.015) && near(h2, 0.93 * 0.985),
            "{u} {h1} {h2}"
        );
        let [u, h1, h2] = shares(t, "background4", None);
        assert!(
            near(u, 0.07) && near(h1, 0.465) && near(h2, 0.465),
            "{u} {h1} {h2}"
        );
        for (hap, m) in [
            ("HD_HTT.paralog1", None),
            ("HD_HTT.c1.1", Some("off_target")),
        ] {
            let [u, h1, h2] = shares(t, hap, m);
            assert!(
                near(u, 0.5) && near(h1, 0.25) && near(h2, 0.25),
                "{hap} {u} {h1} {h2}"
            );
        }
        assert!(!is_background("background") && !is_background("backgroundx1"));
    }

    #[test]
    fn bad_rates_are_problems() {
        let t = Haplotag {
            untagged: 1.5,
            wrong: 0.6,
        };
        assert_eq!(t.check().len(), 2);
        let ok = Haplotag {
            untagged: 0.0,
            wrong: 0.5,
        };
        assert_eq!(ok.check(), Vec::<String>::new());
    }

    #[test]
    fn copy_three_uses_normal_untagged_rate() {
        let t = Haplotag {
            untagged: 0.07,
            wrong: 0.02,
        };
        let mut counts = [0_u32; 4];
        for i in 0..20_000 {
            let hp = t.hp("LOC.c3.1", None, &mut Stream::new(i, "hp3"));
            counts[hp.map_or(0, usize::from)] += 1;
        }
        let share = |k: usize| f64::from(counts[k]) / 20_000.0;
        assert!(
            (share(0) - 0.07).abs() < 0.01 && (share(3) - 0.93 * 0.98).abs() < 0.01,
            "{counts:?}"
        );
    }
}
