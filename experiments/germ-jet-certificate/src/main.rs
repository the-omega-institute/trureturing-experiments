mod interval;
mod policy;
mod render;

use clap::Parser;
use std::fs;
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use tempfile::NamedTempFile;

#[derive(Parser)]
#[command(
    infer_long_args = true,
    about = "Generate or reproduce the golden 61-mode germ jet certificate"
)]
struct Inputs {
    #[arg(long,value_parser=parse_modes)]
    modes: String,
    #[arg(long)]
    output: PathBuf,
    #[arg(long)]
    metadata: PathBuf,
    #[arg(long)]
    check: bool,
}
fn parse_modes(value: &str) -> Result<String, &'static str> {
    if value == "0-60" {
        Ok(value.into())
    } else {
        Err("--modes must be exactly 0-60")
    }
}
fn prepare(path: &Path, data: &str) -> io::Result<NamedTempFile> {
    let directory = path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    fs::create_dir_all(directory)?;
    let mut file = NamedTempFile::new_in(directory)?;
    file.write_all(data.as_bytes())?;
    file.flush()?;
    Ok(file)
}
fn run(inputs: Inputs) -> io::Result<()> {
    let (source, metadata) = render::render();
    if inputs.check {
        if !inputs.output.is_file() || fs::read(&inputs.output)? != source.as_bytes() {
            return Err(io::Error::other(format!(
                "generated output differs: {}",
                inputs.output.display()
            )));
        }
    } else {
        let code = prepare(&inputs.output, &source)?;
        let report = prepare(&inputs.metadata, &metadata)?;
        code.persist(&inputs.output)?;
        report.persist(&inputs.metadata)?;
    }
    Ok(())
}
fn main() -> ExitCode {
    match run(Inputs::parse()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(err) => {
            eprintln!("{err}");
            ExitCode::FAILURE
        }
    }
}
