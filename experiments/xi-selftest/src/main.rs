mod policy;
use std::path::{Path, PathBuf};
use std::process::{Command, ExitCode};
use std::{env, fs, io};

fn suite(assets: &Path, script: &str, inputs: &[PathBuf]) -> io::Result<bool> {
    let status = Command::new("python3")
        .arg("-IB")
        .arg(assets.join(script))
        .args(inputs)
        .env("PYTHONDONTWRITEBYTECODE", "1")
        .status()?;
    Ok(status.success())
}

fn execute() -> io::Result<bool> {
    let binary = env::current_exe()?;
    let assets = binary
        .parent()
        .ok_or_else(|| io::Error::other("selftest distribution is missing"))?;
    let params: Vec<PathBuf> = env::args_os().skip(1).map(PathBuf::from).collect();
    if params.len() != 3 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "expected installed exact-grid, comparison module and publication module paths",
        ));
    }
    for param in &params {
        if !fs::metadata(param)?.is_file() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("invalid component {}", param.display()),
            ));
        }
    }
    let author = suite(assets, "author.pyz", &[])?;
    let comparisons = suite(assets, "readings.py", &params)?;
    Ok(policy::succeeded(author, comparisons))
}

fn main() -> ExitCode {
    match execute() {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::FAILURE,
        Err(err) => {
            eprintln!("xi selftest: {err}");
            ExitCode::from(2)
        }
    }
}
