mod policy;

use std::env;
use std::fmt::Write as _;
use std::process::ExitCode;

const DEFAULT_ENDPOINT: u64 = 1 << 31;
const DEFAULT_WIDTH: u64 = 1 << 19;
const MAX_ENDPOINT: u64 = 10_000_000_000;
const MAX_WIDTH: u64 = 1 << 28;

fn base_primes(stop: u64) -> Vec<u64> {
    let root = stop.isqrt() as usize;
    let mut composite = vec![false; root + 1];
    let mut primes = Vec::new();
    for p in (3..=root).step_by(2) {
        if composite[p] {
            continue;
        }
        primes.push(p as u64);
        if p <= root / p {
            for multiple in (p * p..=root).step_by(2 * p) {
                composite[multiple] = true;
            }
        }
    }
    primes
}

struct Certificate {
    count: u64,
    first_above: u64,
    segments: u64,
    records: Vec<(u64, u64)>,
}

fn sieve(endpoint: u64, width: u64) -> Result<Certificate, &'static str> {
    if !(3..=MAX_ENDPOINT).contains(&endpoint) || !(1..=MAX_WIDTH).contains(&width) {
        return Err("invalid bound/segment size");
    }
    let stop = endpoint + 4096;
    let last_odd = if stop % 2 == 0 { stop - 1 } else { stop };
    let primes = base_primes(stop);
    let mut cert = Certificate {
        count: 1,
        first_above: 0,
        segments: 0,
        records: Vec::new(),
    };
    let mut previous = 2;
    let mut largest = 0;
    let mut lo = 3;
    while lo <= last_odd {
        let hi = policy::segment_end(lo, last_odd, width);
        let mut composite = vec![false; ((hi - lo) / 2 + 1) as usize];
        for &p in &primes {
            if p * p > hi {
                break;
            }
            let mut start = (p * p).max(lo.div_ceil(p) * p);
            if start % 2 == 0 {
                start += p;
            }
            // Adjacent odd multiples of p are p entries apart in this segment.
            for i in (((start - lo) / 2) as usize..composite.len()).step_by(p as usize) {
                composite[i] = true;
            }
        }
        cert.segments += 1;
        for (i, marked) in composite.into_iter().enumerate() {
            if marked {
                continue;
            }
            let prime = lo + 2 * i as u64;
            if policy::new_record(previous, prime, largest) {
                largest = prime - previous;
                cert.records.push((previous, largest));
            }
            if prime > endpoint {
                cert.first_above = prime;
                return Ok(cert);
            }
            cert.count += 1;
            previous = prime;
        }
        lo = hi + 2;
    }
    Err("no prime beyond endpoint in exact scanned padding")
}

impl Certificate {
    fn report(&self, endpoint: u64, width: u64) -> String {
        // Every supported interval begins with 2, 3, so it has at least one record.
        let &(left, gap) = self.records.last().expect("the gap from 2 to 3");
        let mut records = String::new();
        for &(p, d) in &self.records {
            if !records.is_empty() {
                records.push(',');
            }
            write!(records, "[{p},{d}]").unwrap();
        }
        format!(
            "{{\n  \"endpoint\": {endpoint},\n  \"prime_count_to_endpoint\": {},\n  \"first_prime_above\": {},\n  \"max_consecutive_gap\": {gap},\n  \"max_gap_left\": {left},\n  \"max_gap_right\": {},\n  \"segment_odds\": {width},\n  \"segments\": {},\n  \"records\": [{records}]\n}}",
            self.count,
            self.first_above,
            left + gap,
            self.segments,
        )
    }
}

// Match the original decimal std::stoull parser, including its unsigned sign
// handling and consumption of the initial run of digits.
fn number(input: Option<String>, default: u64) -> Result<u64, &'static str> {
    let Some(text) = input else {
        return Ok(default);
    };
    let text = text.trim_start_matches(|c: char| c.is_ascii_whitespace());
    let negative = text.starts_with('-');
    let unsigned = text.strip_prefix(['-', '+']).unwrap_or(text);
    let end = unsigned.bytes().take_while(u8::is_ascii_digit).count();
    if end == 0 {
        return Err(if cfg!(target_os = "macos") {
            "stoull: no conversion"
        } else {
            "stoull"
        });
    }
    let value = unsigned[..end].parse::<u64>().map_err(|_| {
        if cfg!(target_os = "macos") {
            "stoull: out of range"
        } else {
            "stoull"
        }
    })?;
    Ok(if negative {
        value.wrapping_neg()
    } else {
        value
    })
}

fn main() -> ExitCode {
    let mut args = env::args().skip(1);
    let result = (|| {
        let endpoint = number(args.next(), DEFAULT_ENDPOINT)?;
        let width = number(args.next(), DEFAULT_WIDTH)?;
        Ok::<_, &str>(sieve(endpoint, width)?.report(endpoint, width))
    })();
    match result {
        Ok(report) => {
            println!("{report}");
            ExitCode::SUCCESS
        }
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}
