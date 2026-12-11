mod policy;

use std::env;
use std::io::{self, Write};
use std::process::ExitCode;

const SEGMENT: u64 = 1 << 20;
const LADDER: [(u32, u32); 5] = [(2, 8), (6, 48), (14, 224), (30, 960), (75, 1215)];

fn prime_table() -> Vec<u32> {
    let mut composite = vec![false; 65536];
    let mut primes = Vec::new();
    for n in 2..composite.len() {
        if !composite[n] {
            primes.push(n as u32);
            if n <= 255 {
                for multiple in (n * n..composite.len()).step_by(n) {
                    composite[multiple] = true;
                }
            }
        }
    }
    primes
}

/// Call visit once per distinct prime divisor, in ascending order.
fn visit_support(mut number: u32, primes: &[u32], mut visit: impl FnMut(u32)) {
    for &prime in primes {
        if u64::from(prime) * u64::from(prime) > u64::from(number) {
            break;
        }
        if number.is_multiple_of(prime) {
            visit(prime);
            while number.is_multiple_of(prime) {
                number /= prime;
            }
        }
    }
    if number > 1 {
        visit(number);
    }
}

fn radical(number: u32, primes: &[u32]) -> u32 {
    let mut product = 1;
    visit_support(number, primes, |p| product *= p);
    product
}

/// Enumerate all products below y that use each prime at least once.
fn enumerate(support: &[u32], partial: u32, y: u32, visit: &mut impl FnMut(u32)) {
    if let Some((&prime, rest)) = support.split_first() {
        let mut next = policy::extend_below(partial, prime, y);
        while next != 0 {
            enumerate(rest, next, y, visit);
            next = policy::extend_below(next, prime, y);
        }
    } else {
        visit(partial);
    }
}

fn sieve(low: u32, high: u32, primes: &[u32], remaining: &mut Vec<u32>, radicals: &mut Vec<u32>) {
    remaining.clear();
    remaining.extend(low..=high);
    radicals.clear();
    radicals.resize(remaining.len(), 1);
    for &prime in primes {
        if u64::from(prime) * u64::from(prime) > u64::from(high) {
            break;
        }
        let start = (prime - low % prime) % prime;
        for offset in (start as usize..remaining.len()).step_by(prime as usize) {
            let quotient = &mut remaining[offset];
            radicals[offset] *= prime;
            *quotient /= prime;
            while quotient.is_multiple_of(prime) {
                *quotient /= prime;
            }
        }
    }
    for (radical, rest) in radicals.iter_mut().zip(remaining) {
        *radical *= *rest;
    }
}

fn search(
    from: u32,
    limit: u32,
    steps: usize,
    primes: &[u32],
    mut emit: impl FnMut(u32, u32) -> io::Result<()>,
) -> io::Result<u64> {
    let mut count = 0;
    let mut low = u64::from(from);
    let (mut remaining, mut radicals) = (Vec::new(), Vec::new());
    let mut support = Vec::new();
    while low <= u64::from(limit) {
        let high = (low + SEGMENT - 1).min(u64::from(limit));
        let last = (high + steps as u64 - 1) as u32;
        let len = (u64::from(last) - low + 1) as usize;
        for buffer in [&mut remaining, &mut radicals] {
            buffer.clear();
            buffer
                .try_reserve(len)
                .map_err(|_| io::Error::other("allocation failed for segment buffers"))?;
        }
        sieve(low as u32, last, primes, &mut remaining, &mut radicals);
        for (offset, window) in radicals.windows(steps).enumerate() {
            let y = low as u32 + offset as u32;
            if window
                .iter()
                .enumerate()
                .any(|(index, &r)| r == y + index as u32)
            {
                continue;
            }
            support.clear();
            visit_support(window[0], primes, |p| support.push(p));
            let mut status = Ok(());
            enumerate(&support, 1, y, &mut |x| {
                if window
                    .iter()
                    .enumerate()
                    .skip(1)
                    .all(|(i, &target)| radical(x + i as u32, primes) == target)
                {
                    count += 1;
                    if status.is_ok() {
                        status = emit(x, y);
                    }
                }
            });
            status?;
        }
        low = high + 1;
    }
    Ok(count)
}

fn peak_rss_kb() -> Option<u64> {
    let mut sample = std::mem::MaybeUninit::<libc::rusage>::uninit();
    // getrusage initializes sample on success on the supported Unix platforms.
    if unsafe { libc::getrusage(libc::RUSAGE_SELF, sample.as_mut_ptr()) } != 0 {
        return None;
    }
    let raw = unsafe { sample.assume_init() }.ru_maxrss;
    let mut kb = u64::try_from(raw).ok()?;
    if cfg!(target_os = "macos") {
        kb /= 1024;
    }
    (kb > 0).then_some(kb)
}

// Match the archived command's base-ten strtoull semantics, including leading space.
fn number(arg: &str) -> Option<u64> {
    if arg.starts_with('-') || arg.is_empty() {
        return None;
    }
    let trimmed = arg.trim_start_matches(|c: char| c.is_ascii_whitespace() || c == '\u{000b}');
    if let Some(negative) = trimmed.strip_prefix('-') {
        if !negative.bytes().all(|b| b.is_ascii_digit()) {
            return None;
        }
        return Some(negative.parse::<u64>().ok()?.wrapping_neg());
    }
    trimmed.parse().ok()
}

fn run() -> Result<(), (u8, String)> {
    let mut args = env::args_os().map(|a| a.to_string_lossy().into_owned());
    let usage = format!(
        "usage: {} --limit N [--steps k] [--from LO]",
        args.next().unwrap_or_default()
    );
    let (mut limit, mut from, mut steps) = (None, 2, 3);
    while let Some(flag) = args.next() {
        if flag == "--help" {
            println!("{usage}");
            return Ok(());
        }
        if !matches!(flag.as_str(), "--from" | "--steps" | "--limit") {
            return Err((2, format!("unknown option: {flag}\n{usage}")));
        }
        let value = args
            .next()
            .and_then(|s| number(&s))
            .ok_or_else(|| (2, format!("invalid or missing value for {flag}\n{usage}")))?;
        match flag.as_str() {
            "--from" => from = value,
            "--steps" => steps = value,
            _ => limit = Some(value),
        }
    }
    let limit = limit.ok_or_else(|| (2, format!("--limit is required\n{usage}")))?;
    if !(1..=64).contains(&steps) {
        return Err((2, "--steps must be in 1..64".into()));
    }
    if !policy::fits_window(limit, steps) {
        return Err((
            2,
            "--limit plus --steps minus one must not exceed 4294967295".into(),
        ));
    }
    if !(2..=u64::from(u32::MAX)).contains(&from) {
        return Err((2, "--from must be in 2..4294967295".into()));
    }
    let primes = prime_table();
    let mut ladder = Vec::new();
    search(2, 2000, 2, &primes, |x, y| {
        ladder.push((x, y));
        Ok(())
    })
    .map_err(|e| (1, format!("{e}\nladder k=2 limit=2000: search failed")))?;
    if ladder != LADDER {
        return Err((
            1,
            format!("ladder k=2 limit=2000: mismatch; got {ladder:?}"),
        ));
    }
    eprintln!("ladder k=2 limit=2000: ok (5 pairs)");
    let mut output = io::BufWriter::new(io::stdout().lock());
    let count = search(
        from as u32,
        limit as u32,
        steps as usize,
        &primes,
        |x, y| writeln!(output, "{x} {y}"),
    )
    .map_err(|e| (1, e.to_string()))?;
    output
        .flush()
        .map_err(|_| (1, "failed to flush pair output".into()))?;
    let rss = peak_rss_kb()
        .map(|kb| kb.to_string())
        .unwrap_or_else(|| "unavailable".into());
    eprintln!("reached={limit} steps={steps} pairs={count} peak_rss_kb={rss}");
    Ok(())
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err((code, message)) => {
            eprintln!("{message}");
            ExitCode::from(code)
        }
    }
}
