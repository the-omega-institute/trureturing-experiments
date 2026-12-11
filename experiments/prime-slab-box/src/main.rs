mod box_grid;
mod policy;
use box_grid::{Result, make_box};
use std::io::{self, BufRead, BufWriter, Write};
use std::process::ExitCode;

fn run() -> Result<()> {
    let options: Vec<String> = std::env::args().skip(1).collect();
    match options.as_slice() {
        [] => {}
        [flag] if flag == "--protocol" => {
            println!("request-response-v1");
            return Ok(());
        }
        [flag] if flag == "--version" => {
            println!("{} {}", env!("CARGO_PKG_NAME"), env!("CARGO_PKG_VERSION"));
            return Ok(());
        }
        [flag] if flag == "--help" || flag == "-h" => {
            println!(
                "Read one registered coordinate box per JSON line and immediately write its result."
            );
            return Ok(());
        }
        _ => return Err("unknown argument; use --help".into()),
    }
    let mut out = BufWriter::new(io::stdout().lock());
    for line in io::stdin().lock().lines() {
        let pairs: [[u32; 2]; 3] = serde_json::from_str(&line?)?;
        let output = make_box(pairs)?;
        serde_json::to_writer(&mut out, &output)?;
        writeln!(out)?;
        out.flush()?;
    }
    Ok(())
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("prime slab box error: {e}");
            ExitCode::from(2)
        }
    }
}
