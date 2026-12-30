use std::collections::BTreeSet;

const TARGET_PERIOD: u32 = 2916;
const CAP: u32 = 3644;
type Row = (u32, u32, u32, u32);

fn closest(numerator: u32, denominator: u32, period: u32) -> u32 {
    (2 * numerator * period + denominator) / (2 * denominator)
}

fn errors((period, weight, c6, c7): Row) -> (u32, u32) {
    (
        (324 * weight).abs_diff(13 * period),
        (729 * c6)
            .abs_diff(26 * period)
            .max((729 * c7).abs_diff(28 * period)),
    )
}

fn dominates(left: Row, right: Row) -> bool {
    let (d1, v1) = errors(left);
    let (d2, v2) = errors(right);
    d1 * right.0 <= d2 * left.0 && v1 * right.0 <= v2 * left.0
}

fn half_mismatch(bits: &[bool], lag: usize) -> usize {
    (0..bits.len())
        .filter(|&i| bits[i] && !bits[(i + lag) % bits.len()])
        .count()
}

fn frontier() {
    let mut minima = Vec::new();
    for l in 1..=CAP {
        if l == TARGET_PERIOD {
            continue;
        }
        let row = (
            l,
            closest(13, 324, l),
            closest(26, 729, l),
            closest(28, 729, l),
        );
        if minima.iter().any(|&old| dominates(old, row)) {
            continue;
        }
        minima.retain(|&old| !dominates(row, old));
        minima.push(row);
    }
    let expected = [
        (3564, 143, 127, 137),
        (2917, 117, 104, 112),
        (2943, 118, 105, 113),
        (3618, 145, 129, 139),
        (3281, 132, 117, 126),
        (2187, 88, 78, 84),
    ];
    assert_eq!(BTreeSet::from_iter(minima), BTreeSet::from(expected));
    for (l, w, c6, c7) in expected {
        let (l, w, c6, c7) = (l as usize, w as usize, c6 as usize, c7 as usize);
        let long = c7 - c6;
        let singles = c6 - 6 * long;
        let mut word = vec![false; l];
        let mut head = 0;
        for r in 0..long + singles {
            let width = if r == 0 {
                7 + w - c7
            } else if r < long {
                7
            } else {
                1
            };
            word[head..head + width].fill(true);
            head += width + 7;
        }
        assert!(head < l);
        assert_eq!(word.iter().filter(|&&x| x).count(), w);
        assert_eq!(half_mismatch(&word, 6), c6);
        assert_eq!(half_mismatch(&word, 7), c7);
        assert!((1..l).all(|t| half_mismatch(&word, t) > 0));
    }
}

fn boundary_witness() {
    let p = TARGET_PERIOD as usize;
    let mut x = vec![false; p];
    for i in 0..54 {
        x[20 + 9 * i] = true;
    }
    x[p - 10] = true;
    for i in 0..8 {
        let start = 600 + 24 * i;
        let width = if i == 0 { 12 } else { 7 };
        x[start..start + width].fill(true);
    }
    let mut y = x.clone();
    x[p - 2] = true;
    y[p - 1] = true;
    for bits in [&x, &y] {
        assert_eq!(bits.iter().filter(|&&v| v).count(), 117);
        for j in 1..=7 {
            assert_eq!(half_mismatch(bits, j), 4 * (14 + 2 * j));
        }
        assert!((1..p).all(|t| half_mismatch(bits, t) > 0));
    }
    assert_eq!(half_mismatch(&x, 8), 112);
    assert_eq!(half_mismatch(&y, 8), 113);
    for e in 0..=4 {
        let n = (e + 2) * p - 2;
        let survivors = |word: &[bool], deletion| {
            (0..n)
                .filter(|&i| i != deletion)
                .map(|i| word[i % p])
                .collect::<Vec<_>>()
        };
        let a = survivors(&x, p - 2);
        let b = survivors(&y, p - 1);
        assert_eq!(a.iter().zip(b).filter(|&(r, s)| *r != s).count(), 2 * e);
    }
}

fn main() {
    frontier();
    boundary_witness();
    println!("Checked the six period obstructions and their witnesses under the cap {CAP}");
    println!(
        "The calibrated mixed-fault threshold for one flip is 8747; lag eight differs one tick below"
    );
}
