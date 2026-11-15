//! `pack_id<TAB>build<TAB>motifs` for every pack and build, motifs comma-joined in `emit::motifs`
//! order (reference orientation, primary first): a fixture for callers that must pick the same motifs.
//!
//!     cargo run -p tralala-core --example pack_motifs -- packs > pack_motifs.tsv

use std::io::Write;
use std::path::Path;

use tralala_core::{emit, pack::Pack};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let dir = std::env::args()
        .nth(1)
        .ok_or("usage: pack_motifs PACKS_DIR")?;
    let mut paths: Vec<_> = std::fs::read_dir(Path::new(&dir))?
        .filter_map(Result::ok)
        .map(|e| e.path().join("pack.json"))
        .filter(|p| p.is_file())
        .collect();
    paths.sort();
    let mut out = std::io::stdout().lock();
    writeln!(out, "pack_id\tbuild\tmotifs")?;
    for p in paths {
        let (pack, _) = Pack::from_json(&std::fs::read_to_string(&p)?)?;
        for build in pack.builds.keys() {
            writeln!(
                out,
                "{}	{build}	{}",
                pack.id,
                emit::motifs(&pack, build)?.join(",")
            )?;
        }
    }
    Ok(())
}
