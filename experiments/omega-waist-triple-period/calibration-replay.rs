use std::collections::{BTreeMap, BTreeSet};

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

fn check_boundary_witness(antipodal: bool) {
    let p = TARGET_PERIOD as usize;
    let mut x = vec![false; p];
    for i in 0..54 {
        x[20 + 9 * i] = true;
    }
    x[p - 10] = true;
    if antipodal {
        for mark in [20, 29] {
            x[mark] = false;
        }
        for mark in [56, 65] {
            x[mark + p / 2] = true;
        }
    }
    for i in 0..8 {
        let start = 600 + 24 * i;
        let width = if i == 0 {
            12 - usize::from(antipodal)
        } else {
            7
        };
        x[start..start + width].fill(true);
    }
    let mut y = x.clone();
    x[p - 2] = true;
    y[p - 1] = true;
    for bits in [&x, &y] {
        assert_eq!(
            bits.iter().filter(|&&v| v).count(),
            117 - usize::from(antipodal)
        );
        if antipodal {
            assert_eq!(half_mismatch(bits, p / 2), 112);
        }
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

// Returns the numerator on the common error grid 1/(1458 k), and the
// integer half-counts attaining it at the specified trial period 324 k.
fn lag_error(k: u32, first: u32, last: u32) -> (u32, u32, u32) {
    let scaled_first = 4 * k * (14 + 2 * first);
    let scaled_last = 4 * k * (14 + 2 * last);
    let a = (scaled_first + 4) / 9;
    let b = (scaled_last + 4) / 9;
    (
        (9 * a)
            .abs_diff(scaled_first)
            .max((9 * b).abs_diff(scaled_last)),
        a,
        b,
    )
}

fn check_separated_runs(k: u32, first: u32, last: u32, a: u32, b: u32) {
    let weight = 13 * k;
    let mut runs;
    if first == last {
        runs = vec![1; (a - first) as usize];
        runs.push(first + weight - a);
    } else {
        let rise = b - a;
        let step = last - first;
        let whole = rise / step;
        let rest = rise % step;
        assert!(whole > 0);
        runs = vec![last; whole as usize];
        if rest > 0 {
            runs.push(first + rest);
        }
        let singles = a - first * runs.len() as u32;
        runs.extend(std::iter::repeat_n(1, singles as usize));
        runs[0] += weight - b;
    }

    let mut bits = vec![false; (324 * k) as usize];
    let mut start = 0;
    for width in runs {
        let end = start + width as usize;
        bits[start..end].fill(true);
        start = end + last as usize;
    }
    assert!(start < bits.len());
    assert_eq!(bits.iter().filter(|&&bit| bit).count(), weight as usize);
    assert_eq!(half_mismatch(&bits, first as usize), a as usize);
    assert_eq!(half_mismatch(&bits, last as usize), b as usize);
    assert!((1..bits.len()).all(|j| {
        bits.iter()
            .zip(bits.iter().cycle().skip(j))
            .any(|(a, b)| a != b)
    }));
}

fn exact_density_lag_selection() {
    let singles = [(1, 10), (0, 1), (1, 10), (1, 5), (0, 3), (1, 11), (1, 11)];
    let pairs = [
        &[(1, 10), (1, 10), (2, 10), (3, 11), (2, 11), (2, 11)][..],
        &[(1, 10), (1, 5), (0, 3), (1, 11), (1, 11)],
        &[(2, 10), (3, 11), (2, 11), (2, 11)],
        &[(3, 10), (4, 11), (4, 11)],
        &[(3, 11), (3, 11)],
        &[(1, 11)],
        &[],
    ];
    for first in 1..=7 {
        for last in first..=7 {
            let (numerator, k) = if last == first {
                singles[(first - 1) as usize]
            } else {
                pairs[(first - 1) as usize][(last - first - 1) as usize]
            };
            let (error, a, b) = lag_error(k, first, last);
            assert_eq!(error, numerator);
            for rival in 1..=CAP / 324 {
                if 324 * rival != TARGET_PERIOD {
                    assert!(numerator * rival <= lag_error(rival, first, last).0 * k);
                }
            }
            check_separated_runs(k, first, last, a, b);
        }
    }
}

fn known_period_without_weight() {
    let p = TARGET_PERIOD as usize;
    let mut x = vec![false; p];
    for i in 0..56 {
        x[20 + 16 * i] = true;
    }
    for i in 0..7 {
        let start = 1000 + 30 * i;
        x[start..start + 7].fill(true);
    }
    x[p - 8..p - 1].fill(true);
    let mut y = x.clone();
    y[p - 1] = true;

    for bits in [&x, &y] {
        for j in 1..=7 {
            assert_eq!(half_mismatch(bits, j), 56 + 8 * j);
        }
        assert!((1..p).all(|j| half_mismatch(bits, j) > 0));
    }
    assert_eq!(x.iter().filter(|&&bit| bit).count(), 112);
    assert_eq!(y.iter().filter(|&&bit| bit).count(), 113);
    assert_eq!(half_mismatch(&x, 8), 112);
    assert_eq!(half_mismatch(&y, 8), 113);
    assert_eq!(half_mismatch(&x, p / 2), 112);
    assert_eq!(half_mismatch(&y, p / 2), 113);
    for e in 0..=4 {
        let n = (2 * e + 2) * p - 1;
        let mismatches = (0..n)
            .filter(|&i| i != p - 1 && x[i % p] != y[i % p])
            .count();
        assert_eq!(mismatches, 2 * e);
    }
}

fn check_three_block_late_frontier() {
    const BLOCK: usize = 729;
    let mut one_count = vec![false; 3 * BLOCK];
    for block in 0..3 {
        let base = block * BLOCK;
        for i in 0..14 {
            one_count[base + 8 * i] = true;
        }
        one_count[base + 112..base + 120].fill(true);
        one_count[base + 128..base + 136].fill(true);
    }
    one_count[120] = true;
    check_late_rival(&one_count, 1);

    for c in 2_usize..=84 {
        let (singles, sevens) = [0, 2, 6]
            .into_iter()
            .filter_map(|h| c.checked_sub(7 * h).map(|a| (a, h)))
            .find(|&(a, _)| (2..=42).contains(&a))
            .expect("the three intervals cover 2 through 84");
        let mut word = vec![false; 3 * BLOCK];
        let mut position = 0;
        for (width, total, active) in [(1, 42, singles), (7, 6, sevens)] {
            let doubled = (total - active) % 3;
            let tripled = (total - active - doubled) / 3;
            for (copies, slots) in [(1, active - doubled), (2, doubled), (3, tripled)] {
                for _ in 0..slots {
                    for block in 0..copies {
                        let start = block * BLOCK + position;
                        word[start..start + width].fill(true);
                    }
                    position += width + 7;
                }
            }
        }
        assert!(position <= 420);
        check_late_rival(&word, c);
    }
}

fn check_late_rival(word: &[bool], half_count: usize) {
    for j in 1..=7 {
        assert_eq!(half_mismatch(word, j), 42 + 6 * j);
    }
    assert_eq!(half_mismatch(word, 1458), half_count);
    assert_eq!(half_mismatch(word, 2916), half_count);
    // A proper divisor of 2187 also divides 729.
    assert!(half_mismatch(word, 729) > 0);
}

const SPECTRAL_SCALE: i64 = 10_000_000;

const JOINT_BRACKETS: [(i64, i64); 8] = [
    (189784, 189789),
    (341224, 341232),
    (478207, 478218),
    (605810, 605824),
    (726445, 726460),
    (841531, 841549),
    (952007, 952027),
    (9176926, 9177148),
];
const JOINT_PADS: [i64; 8] = [2400, 1900, 2100, 2400, 700, 2300, 1500, 350];
const JOINT_COUNTS: [i64; 8] = [28, 50, 70, 88, 106, 123, 139, 1338];
const ANTIPODAL_SCALE: i64 = 100_000_000_000;
const ANTIPODAL_LOWER: i64 = 91_770_780_259;
const ANTIPODAL_UPPER: i64 = 91_770_780_557;

fn half_count_limits(length: i64, lower: i64, upper: i64, pad: i64, scale: i64) -> (i64, i64) {
    (
        (length * (lower - pad) + 2 * scale - 1) / (2 * scale),
        length * (upper + pad) / (2 * scale),
    )
}

fn check_spectral_grid<const N: usize>(
    brackets: [(i64, i64); N],
    pads: [i64; N],
    counts: [i64; N],
) {
    for length in 1..=i64::from(CAP) {
        let limits = std::array::from_fn::<_, N, _>(|index| {
            let (lower, upper) = brackets[index];
            half_count_limits(length, lower, upper, pads[index], SPECTRAL_SCALE)
        });
        let admitted = limits.iter().all(|(first, last)| first <= last);
        assert_eq!(admitted, length == i64::from(TARGET_PERIOD));
        if admitted {
            assert_eq!(limits, counts.map(|count| (count, count)));
        }
    }
}

fn check_spectral_witness_bounds<const N: usize>(
    brackets: [(i64, i64); N],
    pads: [i64; N],
    counts: [i64; N],
) {
    let period = i64::from(TARGET_PERIOD);
    for (((lower, upper), pad), count) in brackets.into_iter().zip(pads).zip(counts) {
        let twice_count = 2 * SPECTRAL_SCALE * count;
        assert!(twice_count - period * lower < period * pad);
        assert!(period * upper - twice_count < period * pad);
    }
}

fn check_spectral_calibration() {
    // Outward rational enclosures of the seven full-kernel readings.
    const PAD: i64 = 1200;
    const WITNESS_PAD: i64 = 850;
    let brackets = [
        (355816, 355825),
        (631793, 631807),
        (877699, 877718),
        (1104112, 1104135),
        (1316056, 1316083),
        (1516491, 1516522),
        (1707372, 1707407),
    ];
    let counts = [52, 92, 128, 161, 192, 221, 249];
    check_spectral_grid(brackets, [PAD; 7], counts);
    check_spectral_witness_bounds(brackets, [WITNESS_PAD; 7], counts);

    let length = TARGET_PERIOD as usize;
    let mut first = vec![false; length];
    let mut start = 40;
    for (width, multiplicity) in [10, 4, 3, 2, 2, 1, 28].into_iter().enumerate() {
        let width = width + 1;
        for run in 0..multiplicity {
            let size = width + usize::from(width == 7 && run == multiplicity - 1);
            first[start..start + size].fill(true);
            start += size + 7;
        }
    }
    first[length - 10] = true;
    let mut second = first.clone();
    first[length - 2] = true;
    second[length - 1] = true;
    for bits in [&first, &second] {
        assert_eq!(bits.iter().filter(|&&marked| marked).count(), 250);
        for (index, count) in counts.into_iter().enumerate() {
            assert_eq!(half_mismatch(bits, index + 1), count as usize);
        }
        assert_eq!(half_mismatch(bits, length / 2), 250);
    }
    assert_eq!(half_mismatch(&first, 8), 200);
    assert_eq!(half_mismatch(&second, 8), 201);
}

fn check_spectral_antipodal_calibration() {
    let lags = [1, 2, 3, 4, 5, 6, 7, 1458];
    let brackets = JOINT_BRACKETS;
    let pads = JOINT_PADS;
    let counts = JOINT_COUNTS;
    check_spectral_grid(brackets, pads, counts);
    for middle in [2, 3] {
        let subset = [0, 1, middle, 4, 6, 7];
        check_spectral_grid(
            subset.map(|index| brackets[index]),
            subset.map(|index| pads[index]),
            subset.map(|index| counts[index]),
        );
    }
    const WITNESS_MARGIN: i64 = 120;
    check_spectral_witness_bounds(brackets, pads.map(|pad| pad - WITNESS_MARGIN), counts);
    assert!(2 * SPECTRAL_SCALE < 58 * i64::from(TARGET_PERIOD) * WITNESS_MARGIN);

    let period = TARGET_PERIOD as usize;
    let half = period / 2;
    let mut first = vec![false; period];
    let mut position = 40;
    let mut half_offset = 0;
    for (width, multiplicity) in [4, 2, 2, 0, 1, 1, 16].into_iter().enumerate() {
        let width = width + 1;
        for run in 0..multiplicity {
            let extension = if width == 7 && run == multiplicity - 1 {
                1338 - 139
            } else {
                0
            };
            let size = width + extension;
            let start = position + half_offset;
            first[start..start + size].fill(true);
            position += size.max(7);
            half_offset = half - half_offset;
        }
    }
    assert_eq!(position, 1421);
    first[period - 10] = true;
    let mut second = first.clone();
    first[period - 2] = true;
    second[period - 1] = true;
    for bits in [&first, &second] {
        assert_eq!(bits.iter().filter(|&&marked| marked).count(), 1338);
        for (lag, count) in lags.into_iter().zip(counts) {
            assert_eq!(half_mismatch(bits, lag), count as usize);
        }
    }
    assert_eq!(half_mismatch(&first, 8), 125);
    assert_eq!(half_mismatch(&second, 8), 126);
}

fn check_antipodal_tolerance_frontier() {
    const ALL_EARLY: [usize; 7] = [0, 1, 2, 3, 4, 5, 6];
    const SHORT_THREE: [usize; 5] = [0, 1, 2, 4, 6];
    const SHORT_FOUR: [usize; 5] = [0, 1, 3, 4, 6];
    let expected = [(2916, 1338), (3441, 1579)];
    for (early, expected) in [
        (&ALL_EARLY[..], &expected[..]),
        (
            &SHORT_THREE[..],
            &[(2916, 1338), (2918, 1339), (3441, 1579)][..],
        ),
        (&SHORT_FOUR[..], &expected[..]),
    ] {
        let mut candidates = Vec::new();
        for length in 1..=i64::from(CAP) {
            if early.iter().any(|&i| {
                let (a, b) = JOINT_BRACKETS[i];
                let (lo, hi) = half_count_limits(length, a, b, JOINT_PADS[i], SPECTRAL_SCALE);
                lo > hi
            }) {
                continue;
            }
            let (lo, hi) = half_count_limits(
                length,
                ANTIPODAL_LOWER,
                ANTIPODAL_UPPER,
                5_000_000,
                ANTIPODAL_SCALE,
            );
            candidates.extend((lo..=hi).map(|count| (length, count)));
        }
        assert_eq!(candidates, expected);
    }
    // The two rival fractions are above the entire enclosure and the target-period
    // fraction is below it. Both rival errors exceed the standard 0.000035 budget.
    assert!(2 * 1338 * ANTIPODAL_SCALE < 2916 * ANTIPODAL_LOWER);
    assert!(1339_i64 * 3441 < 1579_i64 * 2918);
    for (length, count) in [(2918, 1339), (3441, 1579)] {
        assert!(2 * count * ANTIPODAL_SCALE > length * (ANTIPODAL_UPPER + 3_500_000));
        assert!(2 * count * ANTIPODAL_SCALE < length * (ANTIPODAL_LOWER + 5_000_000));
    }

    let period = 3441;
    let band = |i| (13 * i) % period < 1742;
    let sides = [1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 3, 4, 5, 6];
    let mut word = vec![false; period];
    let starts = (0..period).filter(|&i| band(i) && !band((i + period - 1) % period));
    for (index, start) in starts.enumerate() {
        let width = (0..period).find(|&w| !band((start + w) % period)).unwrap();
        let pair = (index + 1) % 13;
        if pair < 7 {
            let left = sides[pair];
            let right = sides[13 - pair];
            word[start..start + left].fill(true);
            word[start + left + 7..start + width - right - 7].fill(true);
            word[start + width - right..start + width].fill(true);
        } else {
            let left = (width - 7) / 2;
            word[start..start + left].fill(true);
            word[start + left + 7..start + width].fill(true);
        }
    }
    check_tolerance_rival(&word, &[33, 59, 82, 104, 125, 145, 164], &ALL_EARLY, 1579);

    let period = 2918;
    let mut word = vec![false; period];
    let mut position = 8;
    let mut half_offset = 0;
    for (width, multiplicity) in [6, 2, 2, 0, 1, 1, 16].into_iter().enumerate() {
        let width = width + 1;
        for run in 0..multiplicity {
            let extension = if width == 7 && run == multiplicity - 1 {
                1200
            } else {
                0
            };
            let size = width + extension;
            let start = position + half_offset;
            word[start..start + size].fill(true);
            position += (size + 1).max(7);
            half_offset = period / 2 - half_offset;
        }
    }
    assert_eq!(position, 1420);
    check_tolerance_rival(&word, &[28, 50, 70, 88, 106, 123, 139], &SHORT_THREE, 1339);
}

fn check_tolerance_rival(word: &[bool], counts: &[i64; 7], early: &[usize], late: usize) {
    let length = word.len() as i64;
    for (i, &count) in counts.iter().enumerate() {
        assert_eq!(half_mismatch(word, i + 1), count as usize);
    }
    for &i in early {
        let (a, b) = JOINT_BRACKETS[i];
        let scaled_count = 2 * SPECTRAL_SCALE * counts[i];
        assert!(length * (b - JOINT_PADS[i]) < scaled_count);
        assert!(scaled_count < length * (a + JOINT_PADS[i]));
    }
    assert_eq!(half_mismatch(word, 1458), late);
    assert!((1..word.len()).all(|lag| half_mismatch(word, lag) > 0));
}

fn check_spectral_without_parity() {
    let period = TARGET_PERIOD as usize;
    let mut first = vec![false; period];
    let mut position = 40;
    let mut half_offset = 0;
    for (width, multiplicity) in [6, 2, 2, 0, 1, 1, 15].into_iter().enumerate() {
        let width = width + 1;
        for run in 0..multiplicity {
            let extension = if width == 7 && run == multiplicity - 1 {
                1199
            } else {
                0
            };
            let size = width + extension;
            let start = position + half_offset;
            first[start..start + size].fill(true);
            position += size.max(7);
            half_offset = period / 2 - half_offset;
        }
    }
    assert_eq!(position, 1428);
    first[period - 8..period - 1].fill(true);
    let mut second = first.clone();
    second[period - 1] = true;
    let early = [0, 1, 2, 3, 4, 5, 6];
    let counts = [28, 50, 70, 88, 106, 123, 139];
    check_tolerance_rival(&first, &counts, &early, 1338);
    check_tolerance_rival(&second, &counts, &early, 1339);
    assert_eq!(first.iter().filter(|&&marked| marked).count(), 1338);
    assert_eq!(second.iter().filter(|&&marked| marked).count(), 1339);
    assert_eq!(half_mismatch(&first, 8), 127);
    assert_eq!(half_mismatch(&second, 8), 128);
    for errors in 0..=4 {
        let duration = (2 * errors + 2) * period - 1;
        let differences = (0..duration)
            .filter(|&i| i != period - 1 && first[i % period] != second[i % period])
            .count();
        assert_eq!(differences, 2 * errors);
    }
}

fn check_single_spectral_reading() {
    const SCALE: i64 = 10_000_000_000_000;
    const LOWER: i64 = 9_451_303_157_399;
    const UPPER: i64 = 9_451_303_157_496;
    const LAG: usize = 1458;
    const WEIGHT: usize = 1378;
    let period = TARGET_PERIOD as usize;
    let mut candidates = Vec::new();
    for length in 1..=CAP as usize {
        let mut a = length;
        let mut b = LAG;
        while b != 0 {
            (a, b) = (b, a % b);
        }
        let capacity = a * (length / a / 2);
        let (first, last) = half_count_limits(length as i64, LOWER, UPPER, 4_000_000, SCALE);
        candidates.extend((first.max(0)..=last.min(capacity as i64)).map(|count| (length, count)));
    }
    assert_eq!(candidates, [(period, WEIGHT as i64), (3481, 1645)]);
    assert!(2 * WEIGHT as i64 * SCALE < period as i64 * LOWER);
    assert!(period as i64 * (UPPER - 1_000_000) < 2 * WEIGHT as i64 * SCALE);
    assert!(3481_i64 * (UPPER + 3_000_000) < 2 * 1645 * SCALE);
    assert!(2 * 1645 * SCALE < 3481_i64 * (LOWER + 4_000_000));

    let mut rival = vec![false; 3481];
    for index in 0..1645 {
        rival[(2 * index * LAG) % 3481] = true;
    }
    assert_eq!(rival.iter().filter(|&&marked| marked).count(), 1645);
    assert_eq!(half_mismatch(&rival, LAG), 1645);
    assert!((1..rival.len()).all(|lag| half_mismatch(&rival, lag) > 0));

    let mut first = vec![false; period];
    first[40..40 + WEIGHT - 4].fill(true);
    for offset in [27, 18, 10] {
        first[period - offset] = true;
    }
    let mut second = first.clone();
    first[period - 2] = true;
    second[period - 1] = true;
    for word in [&first, &second] {
        assert_eq!(word.iter().filter(|&&marked| marked).count(), WEIGHT);
        assert_eq!(half_mismatch(word, LAG), WEIGHT);
        assert!((1..period).all(|lag| half_mismatch(word, lag) > 0));
    }
    assert_eq!(half_mismatch(&first, 8), 10);
    assert_eq!(half_mismatch(&second, 8), 11);
}

fn gcd(mut left: i64, mut right: i64) -> i64 {
    while right != 0 {
        (left, right) = (right, left % right);
    }
    left
}

fn primitive_half_count_range(period: i64, lag: i64) -> (i64, i64) {
    let cycles = gcd(period, lag);
    let order = period / cycles;
    let upper = cycles * (order / 2) - i64::from(order > 2 && order % 2 == 0);
    (i64::from(order > 1), upper)
}

fn primitive_lag_witness(period: usize, lag: usize, count: usize) -> Vec<bool> {
    let cycles = gcd(period as i64, lag as i64) as usize;
    let order = period / cycles;
    let mut word = vec![false; period];
    if order == 1 {
        assert_eq!(count, 0);
        word[0] = true;
        return word;
    }
    assert!(count > 0);
    if order == 2 && count == cycles {
        word[..cycles].fill(true);
        return word;
    }

    let half = order / 2;
    let full = count / half;
    let remainder = count % half;
    let mut counts = vec![0; cycles];
    counts[..full].fill(half);
    let mut complemented = None;
    if remainder != 0 {
        counts[full] = remainder;
    } else if order > 2 && order % 2 == 0 {
        assert!(full < cycles);
        counts[full - 1] -= 1;
        counts[full] = 1;
        if half == 2 {
            complemented = Some(full);
        }
    } else if full == cycles {
        complemented = Some(0);
    }
    for (class, marks) in counts.into_iter().enumerate() {
        for index in 0..order {
            word[(class + index * lag) % period] =
                (index % 2 == 0 && index < 2 * marks) != (complemented == Some(class));
        }
    }
    word
}

fn check_primitive_lag_capacity() {
    for period in 1..=10 {
        let mut attainable = vec![vec![false; period / 2 + 1]; period];
        for mask in 0..1_usize << period {
            let word: Vec<_> = (0..period).map(|index| mask & (1 << index) != 0).collect();
            if (1..period).all(|lag| half_mismatch(&word, lag) > 0) {
                for (lag, counts) in attainable.iter_mut().enumerate() {
                    counts[half_mismatch(&word, lag)] = true;
                }
            }
        }
        for (lag, counts) in attainable.iter().enumerate() {
            let (first, last) = primitive_half_count_range(period as i64, lag as i64);
            for (count, &exists) in counts.iter().enumerate() {
                assert_eq!(exists, (first..=last).contains(&(count as i64)));
                if exists {
                    check_primitive_witness(period, lag, count);
                }
            }
        }
    }
}

fn check_primitive_witness(period: usize, lag: usize, count: usize) {
    let word = primitive_lag_witness(period, lag, count);
    assert_eq!(half_mismatch(&word, lag), count);
    assert!((1..period).all(|shift| half_mismatch(&word, shift) > 0));
}

fn check_which_lags_force_parity() {
    for period in [4, 8, 12] {
        let mut parities = vec![vec![0_u8; period / 2 + 1]; period];
        for mask in 0..1_usize << period {
            let word: Vec<_> = (0..period).map(|index| mask & (1 << index) != 0).collect();
            let parity = mask.count_ones() % 2;
            if (1..period).all(|lag| half_mismatch(&word, lag) > 0) {
                for (lag, measured) in parities.iter_mut().enumerate() {
                    measured[half_mismatch(&word, lag)] |= 1 << parity;
                }
            }
        }
        for (lag, measured) in parities.iter().enumerate() {
            let (first, last) = primitive_half_count_range(period as i64, lag as i64);
            for (count, &actual) in measured.iter().enumerate() {
                let expected = if !(first..=last).contains(&(count as i64)) {
                    0
                } else if lag == period / 2 {
                    1 << (count % 2)
                } else {
                    3
                };
                assert_eq!(actual, expected);
            }
        }
    }
}

type Fraction = (i64, i64);

fn less(left: Fraction, right: Fraction) -> bool {
    i128::from(left.0) * i128::from(right.1) < i128::from(right.0) * i128::from(left.1)
}

fn adjacent_rivals(count: i64, ranges: &[(i64, i64, i64)]) -> Option<(Fraction, Fraction)> {
    let period = i64::from(TARGET_PERIOD);
    let mut lower = (0, 1);
    let mut upper = (1, 1);
    for &(length, first, last) in ranges {
        let numerator = count * length;
        let floor = numerator / period;
        let ceiling = (numerator + period - 1) / period;
        if floor == ceiling && (first..=last).contains(&floor) {
            return None;
        }
        let left = floor.min(last);
        let right = ceiling.max(first);
        if left >= first && less(lower, (2 * left, length)) {
            lower = (2 * left, length);
        }
        if right <= last && less((2 * right, length), upper) {
            upper = (2 * right, length);
        }
    }
    Some((lower, upper))
}

fn half_gap(lower: Fraction, upper: Fraction) -> Fraction {
    (upper.0 * lower.1 - lower.0 * upper.1, 2 * lower.1 * upper.1)
}

fn largest_one_reading_gap(
    ranges: &[(i64, i64, i64)],
) -> (Fraction, i64, Fraction, Fraction, usize) {
    let period = i64::from(TARGET_PERIOD);
    let mut best = ((0, 1), 0, (0, 1), (1, 1), 0);
    // The endpoint 1 is always itself a rival at period four for an antipodal lag.
    for count in (2..period / 2).step_by(2) {
        if let Some((lower, upper)) = adjacent_rivals(count, ranges) {
            let radius = half_gap(lower, upper);
            if less(best.0, radius) {
                best = (radius, count, lower, upper, 1);
            } else if !less(radius, best.0) {
                best.4 += 1;
            }
        }
    }
    best
}

fn check_optimal_one_reading() {
    const LAG: i64 = 1458;
    let period = TARGET_PERIOD as usize;
    let ranges: Vec<_> = (1..=i64::from(CAP))
        .filter(|&length| length != i64::from(TARGET_PERIOD))
        .map(|length| {
            let (first, last) = primitive_half_count_range(length, LAG);
            (length, first, last)
        })
        .collect();
    assert_eq!(
        largest_one_reading_gap(&ranges),
        ((18, 21_260_548), 1456, (3638, 3643), (2914, 2918), 1)
    );
    check_primitive_witness(3643, LAG as usize, 1819);
    check_primitive_witness(2918, LAG as usize, 1457);

    const SCALE: i64 = 10_000_000_000_000;
    let midpoint = (10_615_693, 10_630_274);
    assert!(less((9_986_283_513_358, SCALE), midpoint));
    assert!(less(midpoint, (9_986_283_521_482, SCALE)));
    // The rational step's enclosure allows inclusive error 8.4e-7.
    let lower = 9_986_283_514_349 - 8_400_000;
    let upper = 9_986_283_514_452 + 8_400_000;
    assert!(less((3638, 3643), (lower, SCALE)));
    assert!(less((upper, SCALE), (2914, 2918)));
    assert!(less((9_986_283_514_452 - 8_400_000, SCALE), (1456, LAG)));
    assert!(less((1456, LAG), (9_986_283_514_349 + 8_400_000, SCALE)));

    let half = period / 2;
    let mut first = vec![false; period];
    first[..half].fill(true);
    for offset in [20, 10, 2, 1] {
        first[half - offset] = false;
    }
    first[period - 10] = true;
    let mut second = first.clone();
    first[period - 2] = true;
    second[period - 1] = true;
    for word in [&first, &second] {
        assert_eq!(word.iter().filter(|&&value| value).count(), 1456);
        assert_eq!(half_mismatch(word, half), 1456);
        assert!((1..period).all(|shift| half_mismatch(word, shift) > 0));
    }
    assert_eq!(half_mismatch(&first, 8), 9);
    assert_eq!(half_mismatch(&second, 8), 10);
}

fn least_lag_for_gap(lower: Fraction, upper: Fraction, order_divisor: i64) -> (u128, Vec<i64>) {
    let mut periods = Vec::new();
    let mut multiple = 1_u128;
    for length in 1..=i64::from(CAP) {
        if length % 4 == 0 {
            continue;
        }
        let first = length * lower.0 / (2 * lower.1) + 1;
        let last = (length * upper.0 - 1) / (2 * upper.1);
        if first <= last {
            periods.push(length);
            let factor = length / gcd(length, 1458 * order_divisor);
            let shared = gcd((multiple % factor as u128) as i64, factor);
            multiple = multiple / shared as u128 * factor as u128;
        }
    }
    (1458 * multiple, periods)
}

fn check_optimal_antipodal_lag() {
    let ranges: Vec<_> = (4..=i64::from(CAP))
        .step_by(4)
        .filter(|&length| length != i64::from(TARGET_PERIOD))
        .map(|length| (length, 1, length / 2 - 1))
        .collect();
    assert_eq!(
        largest_one_reading_gap(&ranges),
        ((8, 3_208_960), 416, (622, 2180), (210, 736), 2)
    );

    let (low_lag, low_periods) = least_lag_for_gap((311, 1090), (105, 368), 1);
    assert_eq!(
        low_periods,
        [
            729, 1458, 1465, 2187, 2194, 2201, 2909, 2923, 2930, 2937, 3638
        ]
    );
    assert_eq!(low_lag, 234_277_726_573_367_233_276_420_890);
    assert_eq!(low_lag % u128::from(TARGET_PERIOD), 1458);
    for length in low_periods {
        assert_eq!(low_lag % length as u128, 0);
    }

    let (high_lag, high_periods) = least_lag_for_gap((263, 368), (779, 1090), 3);
    assert_eq!(
        high_periods,
        [
            1097, 1458, 1819, 1833, 2194, 2555, 2569, 2930, 3277, 3291, 3305, 3638
        ]
    );
    assert_eq!(high_lag, 1_057_890_094_869_078_924_874_875_090);
    assert_eq!(high_lag % u128::from(TARGET_PERIOD), 1458);
    for length in high_periods {
        assert_eq!((3 * high_lag) % length as u128, 0);
    }
    assert!(low_lag < high_lag);

    const SCALE: i64 = 10_000_000_000_000;
    let low_midpoint = (114_449, 401_120);
    assert!(less((2_595_825_457_232, SCALE), low_midpoint));
    assert!(less(low_midpoint, (2_904_096_120_092, SCALE)));
    assert!(less((311, 1090), (416, 1458)));
    assert!(less((416, 1458), (105, 368)));

    let high_midpoint = (286_671, 401_120);
    assert!(less((7_062_418_085_346, SCALE), high_midpoint));
    assert!(less(high_midpoint, (7_210_979_761_367, SCALE)));
    assert!(less((263, 368), (1042, 1458)));
    assert!(less((1042, 1458), (779, 1090)));

    for count in [416, 1042] {
        let mut first = vec![false; TARGET_PERIOD as usize];
        first[40..40 + count - 4].fill(true);
        let period = first.len();
        for offset in [27, 18, 10] {
            first[period - offset] = true;
        }
        let mut second = first.clone();
        first[period - 2] = true;
        second[period - 1] = true;
        for word in [&first, &second] {
            assert_eq!(half_mismatch(word, 1458), count);
            assert!((1..period).all(|shift| half_mismatch(word, shift) > 0));
        }
        assert_eq!(half_mismatch(&first, 8), 10);
        assert_eq!(half_mismatch(&second, 8), 11);
    }
    for (lag, length, count) in [
        (low_lag, 736_u128, 210),
        (low_lag, 2180, 311),
        (high_lag, 736, 263),
        (high_lag, 2180, 779),
    ] {
        check_primitive_witness(length as usize, (lag % length) as usize, count);
    }
}

fn fraction_in_lowest_terms(numerator: i64, denominator: i64) -> Fraction {
    let common = gcd(numerator, denominator);
    (numerator / common, denominator / common)
}

fn minimal_divisibility_requirements(values: BTreeSet<u128>) -> Vec<u128> {
    let mut minimal = Vec::new();
    for value in values {
        if !minimal.iter().any(|&divisor| value % divisor == 0) {
            minimal.push(value);
        }
    }
    minimal
}

fn least_multiplier(lower: Fraction, upper: Fraction, rivals: &[(i64, i64)]) -> u128 {
    let mut multiples = vec![1_u128];
    for &(period, count) in rivals {
        let point = (2 * count, period);
        if !less(lower, point) || !less(point, upper) {
            continue;
        }
        let common = gcd(period, 1458);
        let quotient = period / common;
        let limit = (period - 2 * count) / common;
        let divisors = (limit + 1..=quotient).filter(|divisor| quotient % divisor == 0);
        let mut combinations = BTreeSet::new();
        for divisor in divisors {
            for &previous in &multiples {
                let shared = gcd((previous % divisor as u128) as i64, divisor);
                combinations.insert(previous / shared as u128 * divisor as u128);
            }
        }
        multiples = minimal_divisibility_requirements(combinations);
    }
    multiples[0]
}

fn check_observation_span_frontier() {
    let period = i64::from(TARGET_PERIOD);
    let unavoidable: Vec<_> = (4..=i64::from(CAP))
        .step_by(4)
        .filter(|&length| length != period)
        .map(|length| (length, 1, length / 2 - 1))
        .collect();
    let mut gap_budgets = BTreeMap::<u128, Fraction>::new();
    let mut gap_count = 0;
    for count in (2..period / 2).step_by(2) {
        let center_count = (2 * count, period);
        let Some((left, right)) = adjacent_rivals(count, &unavoidable) else {
            continue;
        };
        let mut lower = BTreeSet::from([fraction_in_lowest_terms(left.0, left.1)]);
        let mut upper = BTreeSet::from([fraction_in_lowest_terms(right.0, right.1)]);
        let mut rivals = Vec::new();
        for length in (1..=i64::from(CAP)).filter(|length| length % 4 != 0) {
            let first = (length * left.0 / (2 * left.1) + 1).max(1);
            let last = ((length * right.0 - 1) / (2 * right.1))
                .min(primitive_half_count_range(length, 1458).1);
            for half_count in first..=last {
                let point = fraction_in_lowest_terms(2 * half_count, length);
                rivals.push((length, half_count));
                if less(point, center_count) {
                    lower.insert(point);
                }
                if less(center_count, point) {
                    upper.insert(point);
                }
            }
        }
        for &a in &lower {
            for &b in &upper {
                gap_count += 1;
                let k = least_multiplier(a, b, &rivals);
                let radius = half_gap(a, b);
                let best = gap_budgets.entry(1458 * k).or_insert((0, 1));
                if less(*best, radius) {
                    *best = radius;
                }
            }
        }
    }
    assert_eq!(gap_count, 5186);
    let expected = [
        (1458, (9, 10630274), 1456, 3643, 2918),
        (4374, (9, 10629548), 4, 2917, 3644),
        (103518, (8, 8359415), 1408, 3295, 2537),
        (129762, (2, 2055539), 1436, 3446, 2386),
        (313470, (8, 8099831), 1396, 2281, 3551),
        (392202, (2, 2008115), 1424, 3602, 2230),
        (610902, (1, 999514), 1372, 3628, 2204),
        (2127222, (8, 7974527), 1456, 3643, 2189),
        (9420138, (7, 6299012), 1412, 3011, 2092),
        (23399442, (7, 5318780), 1456, 3643, 2920),
        (6909422634, (13, 8187346), 1424, 3602, 2273),
        (1394285249826, (13, 8067850), 1228, 2225, 3626),
        (6889690844946, (13, 8027506), 1060, 3634, 2209),
        (12443870163834, (11, 6530329), 1424, 2873, 2273),
        (13212845916930, (1, 531440), 1456, 2912, 2920),
        (455448411765378, (3, 1390372), 1424, 3602, 1544),
        (89032424835061422, (3, 1361872), 1268, 1504, 3622),
        (614872823747016870, (3, 1356124), 1228, 1496, 3626),
        (820262589589445778, (5, 2217956), 1424, 2873, 1544),
        (138624377640616336482, (1, 413792), 1424, 2144, 1544),
        (42405520721965909868646, (1, 406832), 1268, 1504, 2164),
        (461353221732332938949010, (1, 405416), 1228, 1496, 2168),
        (11281114114122224674075410, (1, 402560), 1060, 2176, 1480),
        (234277726573367233276420890, (1, 401120), 416, 2180, 736),
    ];
    let mut best = (0, 1);
    let mut records = Vec::new();
    for (lag, radius) in gap_budgets {
        if less(best, radius) {
            best = radius;
            records.push((lag, fraction_in_lowest_terms(radius.0, radius.1)));
        }
    }
    assert_eq!(
        records,
        expected.map(|(lag, radius, _, _, _)| (lag, radius))
    );

    for (lag, radius, count, left_period, right_period) in expected {
        let ranges: Vec<_> = (1..=i64::from(CAP))
            .filter(|&length| length != period)
            .map(|length| {
                let shift = (lag % length as u128) as i64;
                let (first, last) = primitive_half_count_range(length, shift);
                (length, first, last)
            })
            .collect();
        let (lower, upper) = adjacent_rivals(count, &ranges).unwrap();
        let (numerator, denominator) = half_gap(lower, upper);
        assert_eq!(fraction_in_lowest_terms(numerator, denominator), radius);
        let midpoint = (upper.0 * lower.1 + lower.0 * upper.1, denominator);
        // The separate spectral enclosure at t = 3/50 exceeds every midpoint.
        assert!(less((0, 1), midpoint));
        assert!(less(midpoint, (1, 1)));
        let target_distance = (
            (2 * count * midpoint.1 - midpoint.0 * period).abs(),
            period * midpoint.1,
        );
        assert!(less(target_distance, radius));
        if lag == 610902 {
            const SCALE: i64 = 10_000_000_000_000;
            const BUDGET: i64 = SCALE / 1_000_000;
            let (spectral_low, spectral_high) = (9_410_153_334_433, 9_410_153_334_530);
            let target = (2 * count, period);
            assert!(less(lower, (spectral_low - BUDGET, SCALE)));
            assert!(less((spectral_high + BUDGET, SCALE), upper));
            assert!(less((spectral_high - BUDGET, SCALE), target));
            assert!(less(target, (spectral_low + BUDGET, SCALE)));
            check_primitive_witness(period as usize, 1458, count as usize);
        }
        for ((num, den), length) in [(lower, left_period), (upper, right_period)] {
            let scaled = num * length;
            assert_eq!(scaled % (2 * den), 0);
            check_primitive_witness(
                length as usize,
                (lag % length as u128) as usize,
                (scaled / (2 * den)) as usize,
            );
        }
    }
}

fn recover_cycle(retained: &[bool], period_cap: usize) -> Option<Vec<bool>> {
    if period_cap > (retained.len() + 1) / 4 {
        return None;
    }
    for period in 1..=period_cap {
        // The first alignment deletes original address zero.
        let mut counts = vec![[0_usize; 2]; period];
        for (index, &bit) in retained.iter().enumerate() {
            counts[(index + 1) % period][usize::from(bit)] += 1;
        }
        let minority = |row: [usize; 2]| row[0].min(row[1]);
        let mut errors: usize = counts.iter().copied().map(minority).sum();
        for (index, &bit) in retained.iter().enumerate() {
            if errors <= 1 {
                break;
            }
            let label = usize::from(bit);
            let from = (index + 1) % period;
            let to = index % period;
            errors -= minority(counts[from]);
            counts[from][label] -= 1;
            errors += minority(counts[from]);
            errors -= minority(counts[to]);
            counts[to][label] += 1;
            errors += minority(counts[to]);
        }
        if errors <= 1 {
            return Some(counts.iter().map(|row| row[1] > row[0]).collect());
        }
    }
    None
}

fn check_calibration_decoder() {
    let cap = CAP as usize;
    let period = TARGET_PERIOD as usize;
    let mut word = vec![false; period];
    word[40..1408].fill(true);
    for offset in [27, 18, 10, 2] {
        word[period - offset] = true;
    }
    let mut rival = word.clone();
    rival[period - 2] = false;
    rival[period - 1] = true;
    for candidate in [&word, &rival] {
        assert_eq!(half_mismatch(candidate, 1458), 1372);
        assert!((1..period).all(|shift| half_mismatch(candidate, shift) > 0));
    }
    assert_eq!(half_mismatch(&word, 8), 10);
    assert_eq!(half_mismatch(&rival, 8), 11);
    for (deletion, flip) in [(0, 0), (3 * cap + 21, 2 * cap), (4 * cap - 1, 4 * cap - 2)] {
        let mut retained: Vec<_> = (0..4 * cap)
            .filter(|&address| address != deletion)
            .map(|address| word[(217 + address) % period])
            .collect();
        retained[flip] = !retained[flip];
        let decoded = recover_cycle(&retained, cap).unwrap();
        assert_eq!(decoded.len(), period);
        assert!(
            (0..period).any(|shift| (0..period).all(|i| decoded[i] == word[(i + shift) % period]))
        );
        assert_eq!(half_mismatch(&decoded, 610902 % period), 1372);
    }
    let mut incompatible = vec![false; 23];
    incompatible[8..10].fill(true);
    assert!(recover_cycle(&incompatible, 6).is_none());
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct ClockState {
    // Exact prime factors of the common coordinate scale, in the order 2, 3, 5.
    scale: [i32; 3],
    payload: [i32; 4],
}

#[derive(Clone, Copy)]
enum ClockAction {
    Hold,
    Cross,
    Reverse,
}

#[derive(Clone, Copy)]
struct ClockRule {
    scale_change: [i32; 3],
    action: ClockAction,
}

impl ClockRule {
    fn apply(self, state: ClockState) -> Option<ClockState> {
        let scale = std::array::from_fn(|i| state.scale[i] + self.scale_change[i]);
        if scale.iter().any(|&exponent| exponent < 0) {
            return None;
        }
        let [w, x, y, z] = state.payload;
        let payload = match self.action {
            ClockAction::Hold => state.payload,
            ClockAction::Cross => [w, -y, -z, x],
            ClockAction::Reverse => [w, z, -x, -y],
        };
        Some(ClockState { scale, payload })
    }
}

fn verify_native_clock(rules: [ClockRule; 3], initial_scale: [i32; 3]) -> Vec<bool> {
    let period = TARGET_PERIOD as usize;
    let endpoints = [[0, 1, 2, -3], [0, -2, 3, 1]];
    let dot = |left: [i32; 4], right: [i32; 4]| {
        left.into_iter().zip(right).map(|(x, y)| x * y).sum::<i32>()
    };
    assert_eq!(dot(endpoints[0], endpoints[0]), 14);
    assert_eq!(dot(endpoints[1], endpoints[1]), 14);
    assert_eq!(dot(endpoints[0], endpoints[1]), 1);
    let initial = ClockState {
        scale: initial_scale,
        payload: endpoints[0],
    };
    let mut state = initial;
    let mut seen = BTreeSet::new();
    let mut bits = Vec::with_capacity(period);
    let mut switches = 0;
    for _ in 0..period {
        assert!(seen.insert(state));
        assert!(endpoints.contains(&state.payload));
        bits.push(state.payload == endpoints[1]);
        let next = rules.iter().find_map(|rule| rule.apply(state)).unwrap();
        switches += usize::from(state.payload != next.payload);
        state = next;
    }
    assert_eq!(state, initial);
    assert_eq!(switches, 2);
    assert!(bits[..1544].iter().all(|&bit| !bit));
    assert!(bits[1544..].iter().all(|&bit| bit));
    assert!((1..period).all(|shift| half_mismatch(&bits, shift) > 0));
    assert_eq!(half_mismatch(&bits, period), 0);
    assert_eq!(half_mismatch(&bits, 610902 % period), 1372);
    bits
}

fn hamilton_product([a, b, c, d]: [i32; 4], [w, x, y, z]: [i32; 4]) -> [i32; 4] {
    [
        a * w - b * x - c * y - d * z,
        a * x + b * w + c * z - d * y,
        a * y - b * z + c * w + d * x,
        a * z + b * y - c * x + d * w,
    ]
}

fn conjugate([a, b, c, d]: [i32; 4]) -> [i32; 4] {
    [a, -b, -c, -d]
}

fn check_native_return_clock() {
    use ClockAction::{Cross, Hold, Reverse};
    let factor = [1, 1, -1, 1];
    let endpoints = [[0, 1, 2, -3], [0, -2, 3, 1]];
    for (source, destination, left, right) in [
        (endpoints[0], endpoints[1], factor, factor),
        (
            endpoints[1],
            endpoints[0],
            conjugate(factor),
            conjugate(factor),
        ),
    ] {
        assert_eq!(
            hamilton_product(hamilton_product(left, source), conjugate(right)),
            destination.map(|coordinate| 4 * coordinate)
        );
        let half_units: Vec<_> = (0..8)
            .map(|mask| {
                [
                    1,
                    2 * (mask & 1) - 1,
                    2 * ((mask >> 1) & 1) - 1,
                    2 * ((mask >> 2) & 1) - 1,
                ]
            })
            .collect();
        let mut crossing = Vec::new();
        for &a in &half_units {
            for &b in &half_units {
                if hamilton_product(hamilton_product(a, source), conjugate(b))
                    == destination.map(|coordinate| 4 * coordinate)
                {
                    crossing.push((a, b));
                }
            }
        }
        assert_eq!(crossing, [(left, right)]);
    }
    let three_primes = [
        ClockRule {
            scale_change: [-1, 0, 0],
            action: Hold,
        },
        ClockRule {
            scale_change: [1371, -1, 1],
            action: Cross,
        },
        ClockRule {
            scale_change: [1543, 1, -1],
            action: Reverse,
        },
    ];
    let two_primes = [
        ClockRule {
            scale_change: [-1, -1, 0],
            action: Hold,
        },
        ClockRule {
            scale_change: [2915, -1, 0],
            action: Cross,
        },
        ClockRule {
            scale_change: [-1, 2915, 0],
            action: Reverse,
        },
    ];
    let bits = verify_native_clock(three_primes, [1543, 1, 0]);
    assert_eq!(bits, verify_native_clock(two_primes, [1543, 2915, 0]));

    let period = bits.len();
    let lag = 610902;
    for repeats in 3..=6 {
        let mut competitor = bits.repeat(repeats);
        // The first site has unlike antipodes, the second has like antipodes.
        assert_ne!(bits[100], bits[(100 + lag) % period]);
        assert_eq!(bits[1480], bits[(1480 + lag) % period]);
        competitor[100] = !competitor[100];
        competitor[1480] = !competitor[1480];
        let length = competitor.len();
        assert_eq!(half_mismatch(&competitor, lag % length), repeats * 1372);
        assert_eq!(half_mismatch(&competitor, period), 2);
        assert!((1..length).all(|shift| half_mismatch(&competitor, shift) > 0));
    }
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct ChiralClockState {
    // The full scale is the odd prime tag times two to this exponent.
    tag: u32,
    countdown: usize,
    payload: [i32; 4],
}

struct ChiralRule {
    source: u32,
    target: u32,
    add_to_countdown: usize,
    doubled_factor: [i32; 4],
    right: bool,
}

impl ChiralRule {
    fn apply(&self, state: ChiralClockState) -> Option<ChiralClockState> {
        if state.tag != self.source {
            return None;
        }
        let doubled_payload = if self.right {
            hamilton_product(state.payload, self.doubled_factor)
        } else {
            hamilton_product(self.doubled_factor, state.payload)
        };
        assert!(doubled_payload.iter().all(|x| x % 2 == 0));
        Some(ChiralClockState {
            tag: self.target,
            countdown: state.countdown + self.add_to_countdown,
            payload: doubled_payload.map(|x| x / 2),
        })
    }
}

fn verify_chiral_return_clock(
    bits: &[bool],
    right_first: &[usize],
    one_runs: usize,
    coarse_half_count: usize,
    phase_agreement: bool,
) -> Vec<[i32; 4]> {
    let period = bits.len();
    assert_eq!(period, TARGET_PERIOD as usize);
    assert_eq!(half_mismatch(bits, period / 2), coarse_half_count);
    let starts: Vec<_> = (0..period)
        .filter(|&i| bits[i] != bits[(i + period - 1) % period])
        .collect();
    assert_eq!(starts.len(), 2 * one_runs);
    let lengths: Vec<_> = (0..starts.len())
        .map(|i| (starts[(i + 1) % starts.len()] + period - starts[i]) % period)
        .collect();
    let prime_tags = [
        3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
    ];
    let factor = [1, 1, -1, 1];
    let endpoints = [[0, 1, 2, -3], [0, -2, 3, 1]];
    let mut rules = Vec::new();
    for (i, &start) in starts.iter().enumerate() {
        let next = (i + 1) % starts.len();
        let left = if bits[start] {
            conjugate(factor)
        } else {
            factor
        };
        let right = conjugate(left);
        let (first, second) = if right_first.contains(&((start + lengths[i] - 1) % period)) {
            ((right, true), (left, false))
        } else {
            ((left, false), (right, true))
        };
        rules.push(ChiralRule {
            source: prime_tags[2 * i],
            target: prime_tags[2 * i + 1],
            add_to_countdown: 0,
            doubled_factor: first.0,
            right: first.1,
        });
        rules.push(ChiralRule {
            source: prime_tags[2 * i + 1],
            target: prime_tags[2 * next],
            add_to_countdown: 2 * (lengths[next] - 1),
            doubled_factor: second.0,
            right: second.1,
        });
    }
    let initial = ChiralClockState {
        tag: prime_tags[0],
        countdown: 2 * (lengths[0] - 1),
        payload: endpoints[usize::from(bits[starts[0]])],
    };
    let mut state = initial;
    let mut seen = BTreeSet::new();
    let mut directions = Vec::new();
    for tick in 0..2 * period {
        assert!(seen.insert(state));
        if tick % 2 == 0 {
            assert_eq!(
                state.payload,
                endpoints[usize::from(bits[(starts[0] + tick / 2) % period])]
            );
        }
        assert_eq!(state.payload.iter().map(|x| x * x).sum::<i32>(), 14);
        directions.push(state.payload);
        if state.countdown > 0 {
            state.countdown -= 1;
        } else {
            state = rules.iter().find_map(|rule| rule.apply(state)).unwrap();
        }
    }
    assert_eq!(state, initial);
    let lag = 2 * (610902 % period);
    let size = directions.len();
    let mut total_deficit = 0;
    for phase in 0..2 {
        let deficit = chiral_phase_deficit(&directions, lag, phase);
        if phase_agreement {
            assert_eq!(deficit * 729, 637 * 14 * period as i32);
        } else {
            let expected = [(5941, 6804), (17849, 20412)][phase];
            assert_eq!(deficit * expected.1, expected.0 * 14 * period as i32);
        }
        total_deficit += deficit;
    }
    assert_eq!(total_deficit * 729, 637 * 28 * period as i32);
    assert!(
        (1..size).all(|shift| (0..size).any(|i| directions[i] != directions[(i + shift) % size]))
    );
    directions.rotate_right(2 * starts[0]);
    directions
}

fn chiral_deficit(first: [i32; 4], second: [i32; 4]) -> usize {
    (14 - first
        .into_iter()
        .zip(second)
        .map(|(a, b)| a * b)
        .sum::<i32>()) as usize
}

fn chiral_phase_deficit(directions: &[[i32; 4]], lag: usize, phase: usize) -> i32 {
    (phase..directions.len())
        .step_by(2)
        .map(|i| chiral_deficit(directions[i], directions[(i + lag) % directions.len()]) as i32)
        .sum()
}

fn check_chiral_reversal(bits: &[bool], right_first: usize, forward: &[[i32; 4]]) {
    let period = bits.len();
    let size = forward.len();
    let reversed_bits: Vec<_> = (0..period).map(|i| bits[(period - i) % period]).collect();
    let reversed_right_first: Vec<_> = (0..period)
        .filter(|&i| i != right_first && bits[i] != bits[(i + 1) % period])
        .map(|i| period - 1 - i)
        .collect();
    let backward = verify_chiral_return_clock(&reversed_bits, &reversed_right_first, 5, 1372, true);
    assert_eq!(reversed_right_first.len(), 9);
    assert!((0..size).all(|i| backward[i] == forward[(size - i) % size]));

    assert_same_chiral_pair_histograms(forward, &backward);

    let count_ordered_event = |directions: &[[i32; 4]]| {
        (1..size)
            .step_by(2)
            .filter(|&i| {
                directions[i][0] != 0 && directions[(i + 3) % size] != directions[(i + 695) % size]
            })
            .count()
    };
    assert_eq!(count_ordered_event(forward), 5);
    assert_eq!(count_ordered_event(&backward), 3);
    check_clock_reconstruction(&backward, &[period / 2]);
}

const CLOCK_FIELD: i64 = 58_321;
const CLOCK_ROOT: i64 = 69;

fn clock_power(mut value: i64, mut exponent: usize) -> i64 {
    let mut power = 1;
    while exponent > 0 {
        if exponent % 2 == 1 {
            power = power * value % CLOCK_FIELD;
        }
        value = value * value % CLOCK_FIELD;
        exponent /= 2;
    }
    power
}

fn clock_divide(value: i64, divisor: i64) -> i64 {
    assert_ne!(divisor, 0);
    value * clock_power(divisor, CLOCK_FIELD as usize - 2) % CLOCK_FIELD
}

fn clock_evaluate(coefficients: &[i64], root: i64) -> i64 {
    coefficients.iter().rev().fold(0, |sum, &coefficient| {
        (root * sum + coefficient) % CLOCK_FIELD
    })
}

fn clock_transform(coefficients: &[i64], roots: &[i64]) -> Vec<i64> {
    roots
        .iter()
        .map(|&root| clock_evaluate(coefficients, root))
        .collect()
}

fn crossing_triple_slices(directions: &[[i32; 4]], roots: &[i64], width: usize) -> Vec<Vec<i64>> {
    let period = roots.len();
    let switches: Vec<_> = (0..period)
        .filter(|&i| chiral_deficit(directions[2 * i + 1], directions[2 * i]) == 7)
        .collect();
    assert_eq!(switches.len(), 10);
    let masks: Vec<_> = (0..period)
        .map(|lag| {
            switches.iter().enumerate().fold(0_u16, |mask, (bit, i)| {
                mask | (u16::from(directions[2 * ((i + lag) % period)] != directions[0]) << bit)
            })
        })
        .collect();

    let crossings = switches.len() as i64;
    let mut projections = vec![Vec::with_capacity(period); width];
    let mut row = vec![0; width];
    for &first in &masks {
        row.fill(0);
        for (b, &second) in masks.iter().enumerate() {
            let count = crossings - 2 * i64::from((first ^ second).count_ones());
            for (column, value) in row.iter_mut().enumerate() {
                *value += count * roots[((column + 1) * b) % period];
            }
        }
        for (column, &value) in projections.iter_mut().zip(&row) {
            column.push(value.rem_euclid(CLOCK_FIELD));
        }
    }
    projections
        .iter()
        .map(|row| clock_transform(row, roots))
        .collect()
}

fn clock_endpoint_support(slices: &[Vec<i64>]) -> Vec<bool> {
    let period = slices[0].len();
    (0..period)
        .map(|k| slices[..slices.len() - 2].iter().any(|slice| slice[k] != 0))
        .collect()
}

fn recover_clock_endpoints(slices: &[Vec<i64>], roots: &[i64]) -> Vec<i64> {
    let period = roots.len();
    let supported = clock_endpoint_support(slices);
    assert!(supported[1..=slices.len()].iter().all(|&found| found));
    let mut coefficients = vec![0; period];
    // S_1 sets the scale and S_2 / S_1 is provisionally one.
    coefficients[1] = 1;
    coefficients[2] = 1;
    for l in 2..slices.len() {
        coefficients[l + 1] = clock_divide(
            coefficients[l] * slices[0][l + 1] % CLOCK_FIELD,
            slices[l - 1][2],
        );
    }
    let mut index = slices.len();
    let wrap = loop {
        let step = if supported[(index + 1) % period] {
            1
        } else {
            2
        };
        let next = (index + step) % period;
        assert!(supported[next]);
        let l = (1..slices.len() - 1)
            .find(|&l| slices[l - 1][next] != 0)
            .unwrap();
        let seed = clock_divide(coefficients[l + step], coefficients[l]);
        let ratio = clock_divide(slices[l - 1][next], slices[l + step - 1][index]);
        let coefficient = coefficients[index] * seed % CLOCK_FIELD * ratio % CLOCK_FIELD;
        if next == 1 {
            break coefficient;
        }
        coefficients[next] = coefficient;
        index = next;
    };
    let ratio_power = clock_divide(1, wrap);
    let ratio = (1..CLOCK_FIELD)
        .find(|&x| clock_power(x, period) == ratio_power)
        .unwrap();
    // Residue zero is reached after residue period - 1 in the frequency walk.
    coefficients[0] = coefficients[0] * clock_power(ratio, period - 1) % CLOCK_FIELD;
    let mut power = 1;
    for coefficient in &mut coefficients[1..] {
        *coefficient = *coefficient * power % CLOCK_FIELD;
        power = power * ratio % CLOCK_FIELD;
    }
    let reference = clock_evaluate(&coefficients, 1);
    let scale = clock_divide(1, reference);
    (0..period)
        .map(|j| clock_evaluate(&coefficients, roots[(period - j) % period]) * scale % CLOCK_FIELD)
        .collect()
}

fn recover_midpoints_from_pairs(
    directions: &[[i32; 4]],
    endpoint_signs: &[i64],
) -> (Vec<Option<bool>>, usize) {
    let period = endpoint_signs.len();
    let switches: Vec<_> = (0..period)
        .filter(|&i| endpoint_signs[i] != endpoint_signs[(i + 1) % period])
        .collect();
    let mut by_distance = vec![Vec::new(); period / 2 + 1];
    for (left, &a) in switches.iter().enumerate() {
        for (right, &b) in switches.iter().enumerate().skip(left + 1) {
            let distance = (b - a).min(period - (b - a));
            by_distance[distance].push((left, right));
        }
    }

    let mut adjacent = vec![Vec::new(); switches.len()];
    for (distance, pairs) in by_distance.iter().enumerate() {
        if let &[(left, right)] = pairs.as_slice() {
            adjacent[left].push((right, distance));
            adjacent[right].push((left, distance));
        }
    }

    let mut labels = vec![None; period];
    let mut antipodal = vec![None; switches.len()];
    for &(left, right) in &by_distance[period / 2] {
        antipodal[left] = Some(right);
        antipodal[right] = Some(left);
    }
    labels[switches[0]] = Some(false);
    let mut stack = vec![0];
    if let Some(j) = antipodal[0] {
        labels[switches[j]] = Some(true);
        stack.push(j);
    }
    let mut queries = 0;
    while let Some(i) = stack.pop() {
        let mark = labels[switches[i]].unwrap();
        for &(j, distance) in &adjacent[i] {
            if labels[switches[j]].is_some() {
                continue;
            }
            let count = (0..period)
                .filter(|&i| {
                    chiral_deficit(
                        directions[2 * i + 1],
                        directions[2 * ((i + distance) % period) + 1],
                    ) == 8
                })
                .count();
            assert!(count <= 1);
            labels[switches[j]] = Some(mark ^ (count == 1));
            // Consume the antipodal constraint before considering another read.
            if let Some(other) = antipodal[j] {
                assert!(labels[switches[other]].is_none());
                labels[switches[other]] = Some(mark ^ (count == 0));
                stack.push(other);
            }
            queries += 1;
            stack.push(j);
        }
    }
    assert_eq!(queries + 1 + by_distance[period / 2].len(), switches.len());
    (labels, queries)
}

fn recover_clock_midpoints(
    directions: &[[i32; 4]],
    endpoint_signs: &[i64],
    roots: &[i64],
) -> Vec<Option<bool>> {
    let period = roots.len();
    let switch_indicator: Vec<_> = (0..period)
        .map(|i| i64::from(endpoint_signs[i] != endpoint_signs[(i + 1) % period]))
        .collect();
    let switch_spectrum = clock_transform(&switch_indicator, roots);
    assert!(switch_spectrum.iter().all(|&value| value != 0));
    let anchor = switch_indicator
        .iter()
        .position(|&value| value == 1)
        .unwrap();
    let scale = clock_divide(1, period as i64);
    let odd = |i: usize| directions[2 * (i % period) + 1];

    (0..period)
        .map(|j| {
            if switch_indicator[j] == 0 {
                return None;
            }
            if j == anchor {
                return Some(false);
            }
            let a = (j + period - anchor) % period;
            let distinct: Vec<_> = (0..period)
                .filter(|&start| chiral_deficit(odd(start), odd(start + a)) == 8)
                .collect();
            let counts: Vec<_> = (0..period)
                .map(|b| {
                    distinct
                        .iter()
                        .filter(|&&start| {
                            matches!(chiral_deficit(odd(start), odd(start + b)), 0 | 8)
                        })
                        .count() as i64
                })
                .collect();
            let mut spectrum = clock_transform(&counts, roots);
            for (value, &marked) in spectrum.iter_mut().zip(&switch_spectrum) {
                *value = clock_divide(*value, marked);
            }
            let label = clock_evaluate(&spectrum, roots[anchor]) * scale % CLOCK_FIELD;
            assert!(matches!(label, 0 | 1));
            Some(label == 1)
        })
        .collect()
}

fn check_clock_reconstruction(directions: &[[i32; 4]], expected_zeros: &[usize]) {
    check_clock_reconstruction_allowing_holes(directions, expected_zeros, &[]);
}

fn check_clock_reconstruction_allowing_holes(
    directions: &[[i32; 4]],
    expected_zeros: &[usize],
    marker_zeros: &[usize],
) {
    let period = directions.len() / 2;
    assert!((2..=241).all(|divisor| CLOCK_FIELD % divisor != 0));
    assert_eq!(clock_power(CLOCK_ROOT, period), 1);
    assert_ne!(clock_power(CLOCK_ROOT, period / 2), 1);
    assert_ne!(clock_power(CLOCK_ROOT, period / 3), 1);
    let roots: Vec<_> = (0..period).map(|k| clock_power(CLOCK_ROOT, k)).collect();
    let slices = crossing_triple_slices(directions, &roots, marker_zeros.len() + 3);
    let zeros: Vec<_> = clock_endpoint_support(&slices)
        .iter()
        .enumerate()
        .filter_map(|(k, &found)| (!found).then_some(k))
        .collect();
    assert_eq!(zeros, expected_zeros);
    let endpoint_signs = recover_clock_endpoints(&slices, &roots);
    assert!(
        endpoint_signs
            .iter()
            .all(|&value| value == 1 || value == CLOCK_FIELD - 1)
    );
    let marker: Vec<_> = (0..period)
        .map(|i| i64::from(endpoint_signs[i] != endpoint_signs[(i + 1) % period]))
        .collect();
    let actual_marker_zeros: Vec<_> = clock_transform(&marker, &roots)
        .iter()
        .enumerate()
        .filter_map(|(k, &value)| (value == 0).then_some(k))
        .collect();
    assert_eq!(actual_marker_zeros, marker_zeros);
    let (midpoint_marks, queries) = recover_midpoints_from_pairs(directions, &endpoint_signs);
    assert_eq!(queries, 6);
    if marker_zeros.is_empty() {
        assert_eq!(
            midpoint_marks,
            recover_clock_midpoints(directions, &endpoint_signs, &roots)
        );
    }
    let shift = (0..period)
        .find(|&shift| {
            let reference = directions[2 * shift];
            (0..period).all(|i| {
                (endpoint_signs[i] == endpoint_signs[0])
                    == (directions[2 * ((i + shift) % period)] == reference)
            })
        })
        .unwrap();
    let anchor = midpoint_marks.iter().position(Option::is_some).unwrap();
    let reference = directions[2 * ((anchor + shift) % period) + 1];
    for (i, &mark) in midpoint_marks.iter().enumerate() {
        let payload = directions[2 * ((i + shift) % period) + 1];
        assert_eq!(mark, (payload[0] != 0).then_some(payload != reference));
    }
}

fn assert_same_chiral_pair_histograms(first: &[[i32; 4]], second: &[[i32; 4]]) {
    let size = first.len();
    let histogram = |directions: &[[i32; 4]], lag, phase| {
        let mut counts = [0; 29];
        for i in (phase..size).step_by(2) {
            counts[chiral_deficit(directions[i], directions[(i + lag) % size])] += 1;
        }
        counts
    };
    for lag in 0..size {
        for phase in 0..2 {
            assert_eq!(histogram(first, lag, phase), histogram(second, lag, phase));
        }
    }
}

fn check_midpoint_pair_collision(first: &[[i32; 4]], second: &[[i32; 4]]) {
    assert_ne!(first, second);
    assert_same_chiral_pair_histograms(first, second);
    let size = first.len();
    let count = |directions: &[[i32; 4]]| {
        (1..size)
            .step_by(2)
            .filter(|&i| {
                let initial = directions[i];
                let near = directions[(i + 670) % size];
                let far = directions[(i + 734) % size];
                chiral_deficit(initial, near) == 8 && matches!(chiral_deficit(initial, far), 0 | 8)
            })
            .count()
    };
    assert_eq!(count(first), 0);
    assert_eq!(count(second), 1);
}

fn check_chiral_return_clock() {
    let period = TARGET_PERIOD as usize;
    let half = period / 2;
    let mut six_run = vec![false; period];
    six_run[40..1407].fill(true);
    for position in [20, 27, 39, 1420, 1430] {
        six_run[half + position] = true;
    }
    verify_chiral_return_clock(&six_run, &[], 6, 1372, true);

    let pairs = [
        (false, false),
        (true, true),
        (true, false),
        (false, true),
        (false, false),
        (true, false),
        (false, true),
    ];
    for (second_different_run, last_run, expected_count_at_two) in [(200, 372, 10), (1, 571, 9)] {
        let lengths = [20, 20, 500, second_different_run, 46, 300, last_run];
        let mut bits = Vec::with_capacity(period);
        for coordinate in 0..2 {
            for ((first, second), length) in pairs.into_iter().zip(lengths) {
                let bit = if coordinate == 0 { first } else { second };
                bits.extend(std::iter::repeat_n(bit, length));
            }
        }
        assert_eq!(half_mismatch(&bits, 1), 5);
        assert_eq!(half_mismatch(&bits, 2), expected_count_at_two);
        let directions = verify_chiral_return_clock(&bits, &[half + 19], 5, 1372, true);
        if second_different_run == 1 {
            check_clock_reconstruction(&directions, &[half]);
            check_chiral_reversal(&bits, half + 19, &directions);
        } else {
            check_clock_reconstruction(&directions, &[period / 4, half, 3 * period / 4]);
        }
    }

    for (x, zeros) in [
        (684, &[0, half][..]),
        (685, &[0, period / 3, 2 * period / 3]),
    ] {
        let mut bits = Vec::with_capacity(period);
        for coordinate in 0..2 {
            for ((first, second), length) in pairs.into_iter().zip([42, 43, 1, x, 1, 1, 1370 - x]) {
                let bit = if coordinate == 0 { first } else { second };
                bits.extend(std::iter::repeat_n(bit, length));
            }
        }
        let directions = verify_chiral_return_clock(&bits, &[half + 41], 5, 1372, true);
        check_clock_reconstruction(&directions, zeros);
    }

    let alternative_pairs = [
        (false, false),
        (true, true),
        (false, false),
        (true, true),
        (true, false),
        (false, false),
        (true, false),
    ];
    let mut odd_weight = Vec::with_capacity(period);
    for coordinate in 0..2 {
        for ((first, second), length) in alternative_pairs
            .into_iter()
            .zip([20, 20, 20, 20, 500, 7, 871])
        {
            let bit = if coordinate == 0 { first } else { second };
            odd_weight.extend(std::iter::repeat_n(bit, length));
        }
    }
    assert_eq!(odd_weight.iter().filter(|&&bit| bit).count(), 1451);
    let directions = verify_chiral_return_clock(
        &odd_weight,
        &[half + 19, half + 39, half + 59],
        5,
        1371,
        false,
    );
    check_clock_reconstruction(&directions, &[]);

    for (
        pair_labels,
        widths,
        right_first,
        coarse_count,
        both_phases,
        endpoint_zeros,
        marker_zeros,
    ) in [
        (
            alternative_pairs,
            [18, 18, 19, 18, 496, 14, 875],
            &[half + 17, half + 35, half + 54][..],
            1371,
            false,
            &[][..],
            &[half][..],
        ),
        (
            pairs,
            [17, 18, 497, 4, 51, 300, 571],
            &[half + 16][..],
            1372,
            true,
            &[][..],
            &[period / 4, 3 * period / 4][..],
        ),
        (
            pairs,
            [20, 20, 500, 1, 46, 300, 571],
            &[half + 19, half + 39][..],
            1372,
            true,
            &[half][..],
            &[][..],
        ),
    ] {
        let mut bits = Vec::with_capacity(period);
        for coordinate in 0..2 {
            for ((first, second), length) in pair_labels.into_iter().zip(widths) {
                let bit = if coordinate == 0 { first } else { second };
                bits.extend(std::iter::repeat_n(bit, length));
            }
        }
        let directions =
            verify_chiral_return_clock(&bits, right_first, 5, coarse_count, both_phases);
        check_clock_reconstruction_allowing_holes(&directions, endpoint_zeros, marker_zeros);
    }

    let mut collision_bits = Vec::with_capacity(period);
    for coordinate in 0..2 {
        for ((first, second), length) in pairs.into_iter().zip([32, 32, 335, 351, 22, 351, 335]) {
            let bit = if coordinate == 0 { first } else { second };
            collision_bits.extend(std::iter::repeat_n(bit, length));
        }
    }
    let first = verify_chiral_return_clock(&collision_bits, &[1489, 2207, 2915], 5, 1372, true);
    let second = verify_chiral_return_clock(
        &collision_bits,
        &[398, 1122, 1489, 1856, 2207, 2580, 2915],
        5,
        1372,
        true,
    );
    check_midpoint_pair_collision(&first, &second);

    for runs in 1_i64..=4 {
        for single_pairs in 1..=runs {
            for opposite_pairs in 0..=runs - single_pairs {
                let same_pairs = runs - single_pairs - opposite_pairs;
                for different_midpoints in 0..=same_pairs {
                    for equal_midpoints in 0..=opposite_pairs {
                        let correction = single_pairs - 5 * opposite_pairs
                            + 8 * (different_midpoints - equal_midpoints);
                        assert_ne!(correction % 26, 0);
                    }
                }
            }
        }
    }
}

fn main() {
    check_primitive_lag_capacity();
    check_which_lags_force_parity();
    check_optimal_one_reading();
    println!("Checked the primitive lag capacity and optimal one-reading tolerance");
    check_optimal_antipodal_lag();
    println!("Checked the all-lag tolerance and smallest maximizing antipodal lag");
    check_observation_span_frontier();
    println!("Checked all 24 increases of the single-lag observation-span frontier");
    check_calibration_decoder();
    println!("Decoded the calibrated lag from damaged records without assuming the actual period");
    check_native_return_clock();
    println!("Checked autonomous 2916-step returns and approximate-return competitors");
    check_chiral_return_clock();
    println!(
        "Checked sharp chiral clocks, six-read reconstruction and midpoint pair-law collision"
    );
    check_single_spectral_reading();
    println!("Checked the single-reading calibration and its first rival");
    check_antipodal_tolerance_frontier();
    println!("Checked the sharp antipodal tolerance and both competing periods");
    check_spectral_without_parity();
    println!("Checked the opposite-parity ambiguity without the antipodal reading");
    check_spectral_antipodal_calibration();
    println!("Checked the period, parity, and witnesses for all eight full-kernel intervals");
    check_spectral_calibration();
    println!("Checked the period and witnesses for the seven full-kernel intervals");
    check_three_block_late_frontier();
    println!("Verified all 84 positive rival half-counts for the two late readings");
    exact_density_lag_selection();
    known_period_without_weight();
    println!("Checked seven single-lag and 21 two-lag choices and every nearest-integer witness");
    println!("The known-period, unrestricted-weight threshold for one flip is 11664");
    frontier();
    check_boundary_witness(false);
    check_boundary_witness(true);
    println!("Checked the sharp antipodal parity boundary at 1/1458");
    println!("Checked the six period obstructions and their witnesses under the cap {CAP}");
    println!(
        "The calibrated mixed-fault threshold for one flip is 8747; lag eight differs one tick below"
    );
}
