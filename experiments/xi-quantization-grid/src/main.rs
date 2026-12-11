mod evidence;
mod policy;

use clap::Parser;
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::ToPrimitive;
use serde_json::Value;
use std::error::Error;
use std::io::{self, BufWriter, Write};
use std::process::ExitCode;

type Result<T> = std::result::Result<T, Box<dyn Error>>;

#[derive(Parser)]
#[command(version)]
/// Stream the exact CPU rows for three certified actual-xi intervals supplied as JSON on stdin.
struct Options {
    #[arg(long)]
    first: i64,
    #[arg(long)]
    last: i64,
    /// Write the exact coverage, witnesses and rational tail for this interval.
    #[arg(long)]
    evidence: bool,
}

struct Interval {
    low: BigInt,
    high: BigInt,
    denominator: BigInt,
}

impl Interval {
    fn read(input: &Value, coordinate: &str) -> Result<Self> {
        let items = input[coordinate]
            .as_array()
            .ok_or("expected an [a,b,d] interval")?;
        let [a, b, d] = items.as_slice() else {
            return Err("expected three interval integers".into());
        };
        fn integer(value: &Value) -> Result<BigInt> {
            Ok(value
                .as_number()
                .ok_or("expected an integer")?
                .to_string()
                .parse()?)
        }
        let low = integer(a)?;
        let high = integer(b)?;
        let denominator = integer(d)?;
        if denominator <= BigInt::from(0) || low > high || low < -&denominator || high > denominator
        {
            return Err(format!("invalid normalized interval for {coordinate}").into());
        }
        Ok(Self {
            low,
            high,
            denominator,
        })
    }

    fn certified_bin(&self, resolution: i64) -> Option<i64> {
        let twice_m = 2 * resolution;
        let divisor = &self.denominator * 2;
        let lower = (&self.low * twice_m + &self.denominator).div_floor(&divisor);
        let upper = (&self.high * twice_m + &self.denominator).div_floor(&divisor);
        if lower == upper { lower.to_i64() } else { None }
    }
}

const CLASSES: [&str; 3] = ["indefinite", "singular", "pd"];

struct Grid([Interval; 3]);

impl Grid {
    fn read(input: &Value) -> Result<Self> {
        Ok(Self([
            Interval::read(input, "x")?,
            Interval::read(input, "y")?,
            Interval::read(input, "beta")?,
        ]))
    }

    fn bins(&self, m: i64) -> Option<[i64; 3]> {
        Some([
            self.0[0].certified_bin(m)?,
            self.0[1].certified_bin(m)?,
            self.0[2].certified_bin(m)?,
        ])
    }
}

fn classes(m: i64, kx: i64, ky: i64, kb: i64) -> [u8; 2] {
    let minor = m * m + m * ky - 2 * kx * kx;
    [
        policy::entrywise(kx.abs() < m, ky < m, minor),
        policy::schur(kx.abs() < m, kb.abs() < m),
    ]
}

fn stream(options: Options) -> Result<()> {
    if !policy::valid_range(options.first, options.last) {
        return Err("expected 1 <= first <= last <= 1400000".into());
    }
    let input: Value = serde_json::from_reader(io::stdin().lock())?;
    if options.evidence {
        let grid = Grid::read(&input["intervals"])?;
        let report = evidence::report(&grid, &input, options.first, options.last)?;
        serde_json::to_writer(io::stdout().lock(), &report)?;
        return Ok(());
    }
    let grid = Grid::read(&input)?;
    let mut output = BufWriter::new(io::stdout().lock());
    for m in options.first..=options.last {
        let Some([kx, ky, kb]) = grid.bins(m) else {
            writeln!(output, "{m},unresolved")?;
            continue;
        };
        let [direct, schur] = classes(m, kx, ky, kb);
        writeln!(
            output,
            "{m},{kx},{ky},{kb},{},{}",
            CLASSES[direct as usize], CLASSES[schur as usize]
        )?;
    }
    output.flush()?;
    Ok(())
}

fn main() -> ExitCode {
    match stream(Options::parse()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("xi grid error: {error}");
            ExitCode::from(2)
        }
    }
}
