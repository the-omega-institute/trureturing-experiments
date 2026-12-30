use std::collections::HashMap;

fn circle(word: usize, p: usize) -> (usize, usize) {
    let bit = |i| (word >> (i % p)) & 1;
    let d = (1..=p)
        .find(|&d| (0..p).all(|i| bit(i) == bit(i + d)))
        .unwrap();
    let canon = (0..d)
        .map(|start| (0..d).fold(0, |w, i| w | (bit(start + i) << i)))
        .min()
        .unwrap();
    (d, canon)
}

#[derive(Clone, Copy, Debug)]
struct Entry {
    cycle: (usize, usize),
    period: usize,
    word: usize,
    deletion: usize,
    survivor: u64,
}

fn mismatch(cycle: (usize, usize), lag: usize) -> usize {
    let (period, word) = cycle;
    (0..period)
        .filter(|&i| (word >> i) & 1 != (word >> ((i + lag) % period)) & 1)
        .count()
}

fn differ(a: Entry, b: Entry) -> bool {
    let (p, q) = (a.cycle.0, b.cycle.0);
    p != q || (1..p).any(|lag| mismatch(a.cycle, lag) != mismatch(b.cycle, lag))
}

fn collision(b: usize, n: usize) -> Option<(Entry, Entry)> {
    let mut records = HashMap::<u64, Entry>::new();
    for p in 1..=b {
        let mask = (1 << p) - 1;
        for w in 0..=mask {
            let cycle = circle(w, p);
            if cycle.0 < p {
                continue;
            }
            let prefix = (0..n).fold(0, |v, i| v | ((((w >> (i % p)) & 1) as u64) << i));
            for a in 0..n {
                let low = (1 << a) - 1;
                let survivor = (prefix & low) | ((prefix >> 1) & !low);
                let entry = Entry {
                    cycle,
                    period: p,
                    word: w,
                    deletion: a,
                    survivor,
                };
                for i in 0..n {
                    let v = if i == n - 1 {
                        survivor
                    } else {
                        survivor ^ (1 << i)
                    };
                    if let Some(&old) = records.get(&v) {
                        if differ(entry, old) {
                            return Some((entry, old));
                        }
                    } else {
                        records.insert(v, entry);
                    }
                }
            }
        }
    }
    None
}

fn check_large_lower_bound() {
    let period = 3644;
    let duration = 4 * period - 1;
    let deletion = period - 1;
    let marks: Vec<_> = (0..duration)
        .filter(|&t| t % period == period - 1 && t != deletion)
        .map(|t| t - usize::from(t > deletion))
        .collect();
    assert_eq!(marks, [2 * period - 2, 3 * period - 2]);
    assert_eq!(marks.len(), 2);
    assert_eq!(duration + 1, 14576);
    assert_eq!(5 * period - 1, 18219);
}

fn main() {
    let thresholds = [8, 12, 18, 22, 24, 28, 32, 36, 40, 44];
    for (b, n) in (2..=11).zip(thresholds) {
        if let Some((a, z)) = collision(b, n - 1) {
            println!(
                "B={b}: distinction starts at {n}, witness (p, word, delete) = ({}, {:b}, {}) and ({}, {:b}, {}); distance {}",
                a.period,
                a.word,
                a.deletion,
                z.period,
                z.word,
                z.deletion,
                (a.survivor ^ z.survivor).count_ones()
            );
        } else {
            panic!("no witness at bound {b}");
        }
        assert!(collision(b, n).is_none(), "collision at bound {b}");
    }
    check_large_lower_bound();
}
