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

fn stream(options: Options) -> Result<()> {
    if !policy::valid_range(options.first, options.last) {
        return Err("expected 1 <= first <= last <= 1400000".into());
    }
    let input: Value = serde_json::from_reader(io::stdin().lock())?;
    let x = Interval::read(&input, "x")?;
    let y = Interval::read(&input, "y")?;
    let beta = Interval::read(&input, "beta")?;
    let mut output = BufWriter::new(io::stdout().lock());
    for m in options.first..=options.last {
        // With intervals in [-1,1], each resolved coordinate's absolute value is at most m.
        let (Some(kx), Some(ky), Some(kb)) = (
            x.certified_bin(m),
            y.certified_bin(m),
            beta.certified_bin(m),
        ) else {
            writeln!(output, "{m},unresolved")?;
            continue;
        };
        let minor = m * m + m * ky - 2 * kx * kx;
        let direct = policy::entrywise(kx.abs() < m, ky < m, minor);
        let schur = policy::schur(kx.abs() < m, kb.abs() < m);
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
