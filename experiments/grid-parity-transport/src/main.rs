mod algebra;
mod grid;
mod policy;
mod random;
mod routing;

use serde::Serialize;
use serde_json::ser::{Formatter, Serializer};
use std::ffi::{OsStr, OsString};
use std::io::{self, Write};
use std::os::unix::ffi::OsStrExt;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

const ORIGINAL_SHA256: &str = "9356bd14bba1f256015b4c1d023915dc30c4ffe71ad4e3eab01d0292cce898eb";
const SCOPE: &str = "Finite exact regression checks; paper proofs carry universal claims. No Lean or full grid conjecture claim.";
const DEFAULT_OUTPUT: &str = "parity-transport-verification.json";
const USAGE: &str = "usage: trureturing-grid-parity-transport [-h] [--output OUTPUT]";

#[derive(Serialize)]
struct Report {
    scope: &'static str,
    group: algebra::Group,
    incidence_graphs: usize,
    lattice_words: usize,
    grid_cases: Vec<grid::Case>,
    sharp_abstract_paths: usize,
    overloaded_component_witness: grid::Witness,
    script_sha256: &'static str,
    result: &'static str,
}

// Match the separators of the author's single-line json.dumps output.
struct Spaced;

impl Formatter for Spaced {
    fn begin_array_value<W: ?Sized + Write>(
        &mut self,
        writer: &mut W,
        first: bool,
    ) -> io::Result<()> {
        if first {
            Ok(())
        } else {
            writer.write_all(b", ")
        }
    }

    fn begin_object_key<W: ?Sized + Write>(
        &mut self,
        writer: &mut W,
        first: bool,
    ) -> io::Result<()> {
        self.begin_array_value(writer, first)
    }

    fn begin_object_value<W: ?Sized + Write>(&mut self, writer: &mut W) -> io::Result<()> {
        writer.write_all(b": ")
    }
}

fn calculate(output: &Path) -> io::Result<()> {
    let mut rng = random::Random::seeded(2_026_092_704);
    let report = Report {
        scope: SCOPE,
        group: algebra::group(),
        incidence_graphs: algebra::incidence(),
        lattice_words: algebra::chronology(),
        grid_cases: [(2, 2), (2, 4), (2, 6), (4, 4)]
            .into_iter()
            .map(|(m, n)| grid::run(m, n, &mut rng))
            .collect(),
        sharp_abstract_paths: grid::sharp(&mut rng),
        overloaded_component_witness: grid::witness(&mut rng),
        script_sha256: ORIGINAL_SHA256,
        result: "ALL_LISTED_CHECKS_PASSED",
    };
    if let Some(parent) = output.parent().filter(|p| !p.as_os_str().is_empty()) {
        std::fs::create_dir_all(parent)?;
    }
    let mut content = serde_json::to_vec_pretty(&report)?;
    content.push(b'\n');
    std::fs::write(output, content)?;
    let mut stdout = io::stdout().lock();
    report.serialize(&mut Serializer::with_formatter(&mut stdout, Spaced))?;
    stdout.write_all(b"\n")
}

fn parse(args: impl IntoIterator<Item = OsString>) -> Result<Option<PathBuf>, String> {
    let mut args = args.into_iter();
    let mut output = PathBuf::from(DEFAULT_OUTPUT);
    while let Some(arg) = args.next() {
        let raw = arg.to_string_lossy();
        if raw == "-h" || (raw.len() > 2 && "--help".starts_with(&*raw)) {
            return Ok(None);
        }
        let flag = raw.split('=').next().unwrap();
        if flag.len() <= 2 || !"--output".starts_with(flag) {
            return Err(format!("unrecognized argument: {raw}"));
        }
        if flag.len() != raw.len() {
            // Take the original OsStr so a non-UTF-8 output path remains usable.
            output = OsStr::from_bytes(&arg.as_bytes()[flag.len() + 1..]).into();
        } else {
            let path = args
                .next()
                .ok_or("argument --output: expected one argument")?;
            let display = path.to_string_lossy();
            if display.starts_with('-') && display != "-" && display.parse::<f64>().is_err() {
                return Err("argument --output: expected one argument".into());
            }
            output = path.into();
        }
    }
    Ok(Some(output))
}

fn main() -> ExitCode {
    match parse(std::env::args_os().skip(1)) {
        Err(error) => {
            eprintln!("{USAGE}\n{error}");
            ExitCode::from(2)
        }
        Ok(None) => {
            println!(
                "{USAGE}\n\noptions:\n  -h, --help       show this help message and exit\n  --output OUTPUT"
            );
            ExitCode::SUCCESS
        }
        Ok(Some(output)) => match calculate(&output) {
            Ok(()) => ExitCode::SUCCESS,
            Err(error) => {
                eprintln!("{}: {error}", output.display());
                ExitCode::FAILURE
            }
        },
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn seeded_selections_match_the_author() {
        let bounds = [1, 3, 3, 1, 3, 2, 5, 9, 12, 31, 32, 3, 3, 3, 1, 3];
        let mut rng = random::Random::seeded(2_026_092_704);
        assert_eq!(
            bounds.map(|n| rng.below(n)),
            [0, 0, 2, 0, 2, 1, 3, 2, 10, 15, 15, 0, 2, 2, 0, 0]
        );
    }

    #[test]
    fn a_valid_endpoint_partition_can_have_negative_defect() {
        assert!(policy::balanced(2, 3, 2, 4, 1, 2, 0));
        assert!(!policy::balanced(2, 3, 2, 3, 1, 2, 0));
        assert!(!policy::balanced(2, 4, 2, 4, 1, 2, 0));
    }

    #[test]
    fn output_paths_and_argument_errors() {
        let args = |v: &[&str]| parse(v.iter().map(OsString::from)).map(|p| p.unwrap());
        assert_eq!(args(&[]).unwrap(), Path::new(DEFAULT_OUTPUT));
        assert_eq!(
            args(&["--output", "a", "--output=b"]).unwrap(),
            Path::new("b")
        );
        assert!(args(&["--missing"]).is_err());
        assert!(args(&["--output"]).is_err());
    }
}
