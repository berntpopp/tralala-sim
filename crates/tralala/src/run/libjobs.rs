//! Library stage in the binary: which slice of which haplotype each simulator job gets.

use tralala_core::adapter::Quantity;
use tralala_core::allele::Assembled;
use tralala_core::config::Library;
use tralala_core::library;

use super::{Locus, Res, ctx};

/// One haplotype's input to a simulator: which assembled haplotype, the slice simulated
/// (whole haplotype for WGS, the amplicon otherwise) and how much.
pub(super) struct Job<'a> {
    pub(super) asm: &'a Assembled,
    pub(super) offset: usize,
    pub(super) len: usize,
    pub(super) quantity: Quantity,
}

pub(super) fn library_jobs<'a>(lib: &Library, loci: &'a [Locus]) -> Res<Vec<Job<'a>>> {
    let mut jobs = Vec::new();
    match lib {
        Library::Wgs { coverage, .. } => {
            for l in loci {
                let fractions: Vec<f64> = l.haps.iter().map(|h| h.fraction).collect();
                let cov = library::wgs_coverages(*coverage, l.copies, &fractions);
                for (a, c) in l.asm.iter().zip(cov) {
                    jobs.push(Job {
                        asm: a,
                        offset: 0,
                        len: a.sequence.len(),
                        quantity: Quantity::Coverage(c),
                    });
                }
            }
        }
        Library::Amplicon {
            assay, reads, pcr, ..
        } => {
            let l = loci
                .iter()
                .find(|l| l.pack.assays.amplicon.iter().any(|x| &x.name == assay))
                .ok_or_else(|| format!("library: no pack defines amplicon assay {assay:?}"))?;
            let def = l
                .pack
                .assays
                .amplicon
                .iter()
                .find(|x| &x.name == assay)
                .ok_or("unreachable")?;
            let params = pcr
                .or(def.pcr_bias)
                .ok_or_else(|| format!("library {assay}: no pcr parameters in config or pack"))?;
            let spans = l
                .asm
                .iter()
                .map(|a| {
                    library::find_amplicon(
                        &a.sequence,
                        &def.forward_primer,
                        &def.reverse_primer,
                        assay,
                    )
                })
                .collect::<Result<Vec<_>, _>>()
                .map_err(ctx(&l.pack.id))?;
            let lens: Vec<usize> = spans.iter().map(|(s, e)| e - s).collect();
            let fractions: Vec<f64> = l.haps.iter().map(|h| h.fraction).collect();
            let counts = library::pcr_counts(&lens, &fractions, *reads, &params);
            for ((a, (s, e)), n) in l.asm.iter().zip(spans).zip(counts) {
                jobs.push(Job {
                    asm: a,
                    offset: s,
                    len: e - s,
                    quantity: Quantity::Reads(n),
                });
            }
        }
    }
    Ok(jobs)
}
