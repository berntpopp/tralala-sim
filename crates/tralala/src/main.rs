//! tralala CLI: `validate`, `simulate`, `assay`, `fit-transitions`, `version`. File and process I/O live here, never in core.

mod align;
mod assay;
mod external;
mod fit;
mod io;
mod run;

use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use tralala_core::adapter::{AdapterDef, AdapterKind, NativeBasic};
use tralala_core::aligner::AlignerDef;
use tralala_core::config::RunConfig;
use tralala_core::pack::Pack;

const USAGE: &str = "\
tralala — truth-tracked diploid tandem-repeat haplotype and read simulator

USAGE:
    tralala validate <pack.json | run.toml | adapter.toml | aligner.toml>...
    tralala simulate <run.toml> [--adapters DIR] [--force]
    tralala assay <pack.json> <run_dir> [module]   run pack modules, write run_dir/assay/
    tralala fit-transitions <pack.json> <chains.txt> [--sequences] [--unique]
                    [--pseudocount X] [--segment ID] [--write-pack OUT.json]
                                     fit a repeat chain from observed alleles, print it as JSON
    tralala version

OPTIONS:
    --adapters DIR   adapter definitions (default: adapters)
    --force          write into a non-empty output directory
    --sequences      fit-transitions: lines are repeat sequences, tiled into pack units
    --unique         fit-transitions: drop duplicate chains first (MucOneUp vntr-stats)
    --pseudocount X  fit-transitions: add X to every transition between observed units
    --segment ID     fit-transitions: repeat segment to fit (needed if the pack has several)
    --write-pack F   fit-transitions: also write the pack with that segment's chain replaced
    -h, --help       print this help
";

fn main() -> ExitCode {
    match dispatch() {
        Ok(()) => ExitCode::SUCCESS,
        Err(Failure::Usage(msg)) => {
            say_err(&format!("error: {msg}\n\n{USAGE}"));
            ExitCode::from(2)
        }
        Err(Failure::Run(msg)) => {
            say_err(&format!("error: {msg}"));
            ExitCode::FAILURE
        }
    }
}

enum Failure {
    Usage(String),
    Run(String),
}

impl From<lexopt::Error> for Failure {
    fn from(e: lexopt::Error) -> Self {
        Self::Usage(e.to_string())
    }
}

fn say(msg: &str) {
    let _ = writeln!(std::io::stdout(), "{msg}");
}

fn say_err(msg: &str) {
    let _ = writeln!(std::io::stderr(), "{msg}");
}

fn dispatch() -> Result<(), Failure> {
    use lexopt::prelude::*;
    let mut parser = lexopt::Parser::from_env();
    let cmd = match parser.next()? {
        Some(Value(v)) => v.string()?,
        Some(Short('h') | Long("help")) | None => {
            say(USAGE);
            return Ok(());
        }
        Some(Long("version")) => "version".into(),
        Some(other) => return Err(other.unexpected().into()),
    };
    match cmd.as_str() {
        "version" => {
            say(&format!("tralala {}", env!("CARGO_PKG_VERSION")));
            Ok(())
        }
        "validate" => validate_cmd(&mut parser),
        "simulate" => simulate(&mut parser),
        "assay" => run_assay(&mut parser),
        "fit-transitions" => fit_transitions(&mut parser),
        other => Err(Failure::Usage(format!("unknown command {other:?}"))),
    }
}

fn validate_cmd(parser: &mut lexopt::Parser) -> Result<(), Failure> {
    use lexopt::prelude::*;
    let mut files = Vec::new();
    while let Some(arg) = parser.next()? {
        match arg {
            Short('h') | Long("help") => {
                say(USAGE);
                return Ok(());
            }
            Value(v) => files.push(PathBuf::from(v)),
            other => return Err(other.unexpected().into()),
        }
    }
    if files.is_empty() {
        return Err(Failure::Usage("validate needs at least one file".into()));
    }
    validate(&files)
}

fn simulate(parser: &mut lexopt::Parser) -> Result<(), Failure> {
    use lexopt::prelude::*;
    let (mut config, mut adapters, mut force) = (None, PathBuf::from("adapters"), false);
    while let Some(arg) = parser.next()? {
        match arg {
            Short('h') | Long("help") => {
                say(USAGE);
                return Ok(());
            }
            Long("adapters") => adapters = parser.value()?.into(),
            Long("force") => force = true,
            Value(v) if config.is_none() => config = Some(PathBuf::from(v)),
            other => return Err(other.unexpected().into()),
        }
    }
    let config = config.ok_or_else(|| Failure::Usage("simulate needs <run.toml>".into()))?;
    let opts = run::Opts {
        config,
        adapters,
        force,
    };
    let (out, warnings) = run::simulate(&opts).map_err(Failure::Run)?;
    for w in warnings {
        say_err(&format!("warning: {w}"));
    }
    say(&format!("wrote {}", out.display()));
    Ok(())
}

fn fit_transitions(parser: &mut lexopt::Parser) -> Result<(), Failure> {
    use lexopt::prelude::*;
    let (mut files, mut segment, mut write_pack) = (Vec::new(), None, None);
    let (mut sequences, mut unique, mut pseudocount) = (false, false, 0.0);
    while let Some(arg) = parser.next()? {
        match arg {
            Short('h') | Long("help") => {
                say(USAGE);
                return Ok(());
            }
            Long("sequences") => sequences = true,
            Long("unique") => unique = true,
            Long("pseudocount") => pseudocount = parser.value()?.parse()?,
            Long("segment") => segment = Some(parser.value()?.string()?),
            Long("write-pack") => write_pack = Some(PathBuf::from(parser.value()?)),
            Value(v) => files.push(PathBuf::from(v)),
            other => return Err(other.unexpected().into()),
        }
    }
    let [pack, input]: [PathBuf; 2] = files
        .try_into()
        .map_err(|_| Failure::Usage("fit-transitions needs <pack.json> <chains.txt>".into()))?;
    let opts = fit::Opts {
        pack,
        input,
        segment,
        sequences,
        unique,
        pseudocount,
        write_pack,
    };
    let (chain, summary) = fit::run(&opts).map_err(Failure::Run)?;
    say(&chain);
    say_err(&summary);
    Ok(())
}

fn run_assay(parser: &mut lexopt::Parser) -> Result<(), Failure> {
    use lexopt::prelude::*;
    let mut args = Vec::new();
    while let Some(arg) = parser.next()? {
        match arg {
            Short('h') | Long("help") => {
                say(USAGE);
                return Ok(());
            }
            Value(v) => args.push(PathBuf::from(v)),
            other => return Err(other.unexpected().into()),
        }
    }
    let (pack, run, module) = match args.as_slice() {
        [p, r] => (p, r, None),
        [p, r, m] => (p, r, Some(m.to_string_lossy())),
        _ => {
            return Err(Failure::Usage(
                "assay needs <pack.json> <run_dir> [module]".into(),
            ));
        }
    };
    for line in assay::assay(pack, run, module.as_deref()).map_err(Failure::Run)? {
        say(&line);
    }
    Ok(())
}

/// Validate each file by kind: `.json` = locus pack; `.toml` with `[run]` = run config, else adapter.
fn validate(files: &[PathBuf]) -> Result<(), Failure> {
    let mut failed = 0;
    for f in files {
        match validate_one(f) {
            Ok(warnings) => {
                for w in &warnings {
                    say_err(&format!("{}: warning: {w}", f.display()));
                }
                say(&format!(
                    "{}: ok ({} warnings)",
                    f.display(),
                    warnings.len()
                ));
            }
            Err(e) => {
                say_err(&format!("{}: {e}", f.display()));
                failed += 1;
            }
        }
    }
    if failed > 0 {
        return Err(Failure::Run(format!(
            "{failed} of {} files invalid",
            files.len()
        )));
    }
    Ok(())
}

fn validate_one(f: &Path) -> Result<Vec<String>, String> {
    let text = std::fs::read_to_string(f).map_err(|e| e.to_string())?;
    let is_json = f.extension().is_some_and(|e| e == "json");
    if is_json {
        return Pack::from_json(&text)
            .map(|(_, r)| r.warnings)
            .map_err(|e| e.to_string());
    }
    let table: toml::Table = toml::from_str(&text).map_err(|e| e.to_string())?;
    if table.contains_key("run") {
        let cfg = RunConfig::from_toml(&text).map_err(|e| e.to_string())?;
        let kids = tralala_core::sweep::expand(&cfg).map_err(|e| e.to_string())?;
        run::check_haplotypes(&cfg, &kids).map(|()| Vec::new())
    } else if table.contains_key("index_format") {
        AlignerDef::from_toml(&text)
            .map(|_| Vec::new())
            .map_err(|e| e.to_string())
    } else {
        let def = AdapterDef::from_toml(&text).map_err(|e| e.to_string())?;
        if def.kind == AdapterKind::Native {
            NativeBasic::from_def(&def).map_err(|e| e.to_string())?;
        }
        Ok(Vec::new())
    }
}
