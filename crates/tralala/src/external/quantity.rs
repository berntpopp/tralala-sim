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

/// Reads (pairs for paired adapters) a job asks the tool for: a passed count as is, a passed
/// coverage as `round(coverage * len / bases)` (round to nearest, as ReSeq2 rounds); `None` when
/// unknown (coverage without `read_len_param`, or invalid). Only 0 matters: such a job is not run.
/// ponytail: ReSeq2 divides by its profile's unclipped mean read length and by 1 − its adapter
/// share, so below one read length a job may round to 1 here and to 0 there (still a hard error);
/// upgrade: the tool's own formula per adapter.
#[expect(
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "coverage is checked finite and >= 0; lengths fit f64 exactly below 2^53"
)]
pub(crate) fn expected_reads(def: &AdapterDef, passed: Quantity, len: usize) -> Option<u64> {
    match passed {
        Quantity::Reads(n) => Some(n),
        Quantity::Coverage(c) if c.is_finite() && c >= 0.0 => {
            let b = bases_per_read(def, len).filter(|&b| b > 0)?;
            Some((c * len as f64 / b as f64).round() as u64)
        }
        Quantity::Coverage(_) => None,
    }
}
