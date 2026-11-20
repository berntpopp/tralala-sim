//! The quantity a command adapter is asked for: coverage <-> reads conversion and the expected
//! read count of a job.

use tralala_core::adapter::{AdapterDef, Quantity};

/// The quantity passed to the tool for a job over `len` bases, and the bases per read used when
/// it had to be converted (`None` = passed as requested). A read is a pair for paired adapters.
/// coverage = reads * bases / len; reads = ceil(coverage * len / bases), as `NativeBasic` counts.
#[expect(
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "coverage is checked finite and >= 0; counts and lengths fit f64 exactly below 2^53"
)]
pub(crate) fn tool_quantity(
    def: &AdapterDef,
    q: Quantity,
    len: usize,
) -> Result<(Quantity, Option<u64>), String> {
    let accepts = |k: &str| def.quantity.iter().any(|x| x == k);
    if matches!(q, Quantity::Coverage(_)) && accepts("coverage")
        || matches!(q, Quantity::Reads(_)) && accepts("reads")
    {
        return Ok((q, None));
    }
    // A read cannot be longer than its haplotype: long reads on a short amplicon are clipped to it,
    // so converting with the declared mean alone overshoots the read count by mean/len.
    // ponytail: reads that start near a haplotype end are clipped too (len a few times the read
    // length still overshoots a little); upgrade: the expected clipped length under the length model.
    let not_accepted = format!("quantity {q:?} not accepted (accepts {:?})", def.quantity);
    let bases = bases_per_read(def, len).ok_or_else(|| {
        format!(
            "{not_accepted}; to convert, set read_len_param to a params key holding the \
             mean read length in bases"
        )
    })?;
    if len == 0 {
        return Err(format!(
            "{not_accepted}; cannot convert for an empty haplotype"
        ));
    }
    let passed = match q {
        Quantity::Reads(n) => Quantity::Coverage(n as f64 * bases as f64 / len as f64),
        Quantity::Coverage(c) if c.is_finite() && c >= 0.0 => {
            // ponytail: ceil gives each job >= 1 read, inflating a copy split into many small jobs
            // (somatic components; native rounds stochastically); no shipped adapter is reads-only;
            // upgrade: floor + Bernoulli(fract) on a job-seeded stream, as NativeBasic::count.
            Quantity::Reads((c * len as f64 / bases as f64).ceil() as u64)
        }
        Quantity::Coverage(c) => return Err(format!("invalid coverage {c}")),
    };
    Ok((passed, Some(bases)))
}

/// Bases per read from `params[read_len_param]`, clipped to `len`, doubled for paired adapters.
fn bases_per_read(def: &AdapterDef, len: usize) -> Option<u64> {
    let read_len: u64 = def.params.get(def.read_len_param.as_ref()?)?.parse().ok()?;
    let paired = def.outputs.as_ref().is_some_and(|o| o.reads.len() == 2);
    Some(read_len.min(len as u64) * if paired { 2 } else { 1 })
}

/// Whether a job yields zero reads without running the tool: a passed quantity of exactly 0, or,
/// with `skip_rounded_zero`, a passed coverage whose `coverage * len / bases` rounds (to nearest,
/// as ReSeq2 rounds) to 0 reads (pairs for paired adapters).
/// ponytail: ReSeq2 divides by its profile's unclipped mean read length and by 1 − its adapter
/// share, so below one read length a job may round to 1 here and to 0 there (still a hard error);
/// upgrade: the tool's own formula per adapter.
#[expect(
    clippy::cast_precision_loss,
    reason = "lengths fit f64 exactly below 2^53"
)]
pub(crate) fn expects_zero(def: &AdapterDef, passed: Quantity, len: usize) -> bool {
    match passed {
        Quantity::Reads(n) => n == 0,
        Quantity::Coverage(0.0) => true,
        Quantity::Coverage(c) if def.skip_rounded_zero && c.is_finite() && c > 0.0 => {
            bases_per_read(def, len)
                .filter(|&b| b > 0)
                .is_some_and(|b| (c * len as f64 / b as f64).round() == 0.0)
        }
        Quantity::Coverage(_) => false,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quantity_conversion() {
        let def = |accepts: &str, len: Option<&str>, mates: usize| {
            let mut d =
                AdapterDef::from_toml(include_str!("../../../../adapters/fake.toml")).unwrap();
            d.quantity = vec![accepts.into()];
            d.read_len_param = len.map(String::from);
            d.outputs.as_mut().unwrap().reads = vec!["{out_dir}/r.fq".into(); mates];
            d
        };
        let reads_only = def("reads", Some("read_len"), 1);
        // ceil(2.5 * 300 / 50) = 15 exactly; 2.51 rounds up to 16; native quantities pass through.
        let q = |d: &AdapterDef, q, len| tool_quantity(d, q, len).unwrap();
        assert_eq!(
            q(&reads_only, Quantity::Coverage(2.5), 300),
            (Quantity::Reads(15), Some(50))
        );
        assert_eq!(
            q(&reads_only, Quantity::Coverage(2.51), 300),
            (Quantity::Reads(16), Some(50))
        );
        assert_eq!(
            q(&reads_only, Quantity::Reads(4), 300),
            (Quantity::Reads(4), None)
        );
        // Paired output: a read is a pair, 2 x 50 bases.
        assert_eq!(
            q(
                &def("reads", Some("read_len"), 2),
                Quantity::Coverage(1.0),
                1000
            ),
            (Quantity::Reads(10), Some(100))
        );
        assert_eq!(
            q(
                &def("coverage", Some("read_len"), 2),
                Quantity::Reads(3),
                400
            ),
            (Quantity::Coverage(0.75), Some(100))
        );
        // A 30 bp haplotype clips 50 bp reads to 30: 4 reads are 4x depth, not 4 * 50 / 30.
        assert_eq!(
            q(
                &def("coverage", Some("read_len"), 1),
                Quantity::Reads(4),
                30
            ),
            (Quantity::Coverage(4.0), Some(30))
        );
        let e = tool_quantity(&def("coverage", None, 1), Quantity::Reads(3), 300).unwrap_err();
        assert!(
            e.contains("not accepted") && e.contains("set read_len_param"),
            "{e}"
        );
        assert!(tool_quantity(&reads_only, Quantity::Coverage(f64::NAN), 300).is_err());
        assert!(tool_quantity(&reads_only, Quantity::Coverage(1.0), 0).is_err());
    }
}
