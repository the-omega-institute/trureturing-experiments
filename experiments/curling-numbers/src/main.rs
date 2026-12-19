mod policy;

use std::{
    env,
    io::{self, Write},
    process::ExitCode,
};

const MAX_LENGTH: u32 = 63;
const MAX_TAIL: u8 = 120;
const USAGE: &str = "usage: curling n [shard stride]";

/// Largest number of consecutive copies of a nonempty suffix.
fn curling(word: &[u8]) -> u8 {
    let mut best = 1;
    for width in 1..=word.len() / 2 {
        let mut blocks = word.rchunks_exact(width);
        let suffix = blocks.next().unwrap();
        let repeats = 1 + blocks.take_while(|block| *block == suffix).count();
        best = best.max(repeats);
    }
    // Even a prefixed word with all 120 appends has fewer than 256 symbols.
    best as u8
}

fn tail_length(word: &[u8], scratch: &mut Vec<u8>) -> Option<u8> {
    scratch.clear();
    scratch.extend_from_slice(word);
    for steps in 0..=MAX_TAIL {
        let next = curling(scratch);
        if next == 1 {
            return Some(steps);
        }
        if steps < MAX_TAIL {
            scratch.push(next);
        }
    }
    None
}

fn enumerate(n: u32, shard: u64, stride: u64, mut output: impl Write) -> Result<(), String> {
    let end = 1_u64 << n;
    let mut mask = shard;
    let mut total = 0_u64;
    let mut rotten = 0_u64;
    let mut doubly = 0_u64;
    let mut prefixed = vec![2; n as usize + 1];
    let mut scratch = Vec::with_capacity(prefixed.len() + usize::from(MAX_TAIL));
    while mask < end {
        for (index, symbol) in prefixed[1..].iter_mut().enumerate() {
            *symbol = 2 + ((mask >> index) & 1) as u8;
        }
        let mut measure = |word: &[u8]| {
            tail_length(word, &mut scratch)
                .ok_or_else(|| format!("OMEGA BOUND EXCEEDED at n={n} mask={mask}"))
        };
        let t = measure(&prefixed[1..])?;
        prefixed[0] = 2;
        let a = measure(&prefixed)?;
        prefixed[0] = 3;
        let b = measure(&prefixed)?;
        let (is_rotten, is_doubly) = policy::classify(t, a, b);
        rotten += u64::from(is_rotten);
        if is_doubly {
            doubly += 1;
            let word: String = prefixed[1..]
                .iter()
                .map(|&v| char::from(b'0' + v))
                .collect();
            writeln!(
                output,
                "*** DOUBLY ROTTEN | n={n} mask={mask} |{word} tau={t} tau2={a} tau3={b}"
            )
            .and_then(|_| output.flush())
            .map_err(|err| err.to_string())?;
        }
        total += 1;
        mask = policy::next_mask(mask, stride, end);
    }
    writeln!(
        output,
        "n={n} shard={shard}/{stride} words={total} rotten={rotten} doubly={doubly}"
    )
    .and_then(|_| output.flush())
    .map_err(|err| err.to_string())
}

fn main() -> ExitCode {
    let args: Vec<_> = env::args().skip(1).collect();
    // The historical caller consumes a shard only when a stride is present.
    let params = args.first().and_then(|length| {
        let n = length.parse().ok()?;
        let (shard, stride) = if args.len() >= 3 {
            (args[1].parse().ok()?, args[2].parse().ok()?)
        } else {
            (0, 1)
        };
        Some((n, shard, stride))
    });
    let Some((n, shard, stride)) = params.filter(|&(n, _, s)| n <= MAX_LENGTH && s > 0) else {
        eprintln!("{USAGE}");
        return ExitCode::from(2);
    };
    match enumerate(n, shard, stride, io::BufWriter::new(io::stdout().lock())) {
        Ok(()) => ExitCode::SUCCESS,
        Err(reason) => {
            eprintln!("{reason}");
            ExitCode::from(3)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn article_examples_and_strict_comparisons() {
        let mut scratch = Vec::new();
        assert_eq!(tail_length(&[3, 2, 3, 2, 3], &mut scratch), Some(4));
        assert_eq!(tail_length(&[2, 3, 2, 3, 2, 3], &mut scratch), Some(2));
        assert_eq!(policy::classify(4, 2, 4), (true, false));
        assert_eq!(policy::classify(4, 4, 4), (false, false));
        assert_eq!(policy::classify(4, 2, 3), (true, true));
        assert_eq!(policy::next_mask(1, u64::MAX, 128), 128);
    }
}
