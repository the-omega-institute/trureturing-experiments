use std::collections::BTreeMap;

const HALF: usize = 1458;
const PERIOD: usize = 2 * HALF;
const CROSSINGS: usize = 10;

fn endpoint_word(a: usize, c: usize) -> Vec<bool> {
    let labels = [[0, 0], [1, 1], [1, 0], [0, 1], [0, 0], [1, 0], [0, 1]];
    let widths = [a, a, c, 686 - c, 86 - 2 * a, 686 - c, c];
    let mut endpoints = Vec::with_capacity(PERIOD);
    for half in 0..2 {
        for (pair, width) in labels.into_iter().zip(widths) {
            endpoints.extend(std::iter::repeat_n(pair[half] == 1, width));
        }
    }
    assert_eq!(endpoints.len(), PERIOD);
    endpoints
}

fn check_pair_law(sites: &[usize; CROSSINGS], first: [bool; CROSSINGS], second: [bool; CROSSINGS]) {
    let mut distance_bins = BTreeMap::new();
    let mut pairs = Vec::new();
    for (left, &start) in sites.iter().enumerate() {
        for (right, &end) in sites.iter().enumerate().skip(left + 1) {
            let lag = end - start;
            let distance = lag.min(PERIOD - lag);
            let next_bin = distance_bins.len();
            let bin = *distance_bins.entry(distance).or_insert(next_bin);
            pairs.push((left, right, bin));
        }
    }
    let bins = |labels: [bool; CROSSINGS]| {
        let mut counts = vec![0_u8; distance_bins.len()];
        for &(left, right, bin) in &pairs {
            counts[bin] += u8::from(labels[left] != labels[right]);
        }
        counts
    };
    let expected = bins(first);
    assert_eq!(bins(second), expected);
    let antipodes: Vec<_> = sites
        .iter()
        .enumerate()
        .take_while(|&(_, site)| *site < HALF)
        .filter_map(|(i, &site)| sites.binary_search(&(site + HALF)).ok().map(|j| (i, j)))
        .collect();
    assert_eq!(antipodes.len(), 3);
    let mut calibrated = 0;
    let mut matches = 0;
    for mask in 0..(1 << CROSSINGS) {
        let labels = std::array::from_fn(|i| mask & (1 << i) != 0);
        if labels[0] || antipodes.iter().any(|&(i, j)| labels[i] == labels[j]) {
            continue;
        }
        calibrated += 1;
        if bins(labels) == expected {
            assert!(labels == first || labels == second);
            matches += 1;
        }
    }
    assert_eq!(calibrated, 64);
    assert_eq!(matches, 2);
}

fn separating_span(
    sites: &[usize; CROSSINGS],
    first: [bool; CROSSINGS],
    second: [bool; CROSSINGS],
) -> usize {
    let index = |i: usize| sites[i % CROSSINGS] + PERIOD * (i / CROSSINGS);
    let mut differences = BTreeMap::<(usize, usize), [i32; 3]>::new();
    for i in 0..CROSSINGS {
        for j in i + 1..i + CROSSINGS {
            for k in j + 1..i + CROSSINGS {
                let middle = index(j) - index(i);
                let span = index(k) - index(i);
                let totals = differences.entry((span, middle)).or_default();
                for (delta, (left, right)) in totals.iter_mut().zip([(i, j), (i, k), (j, k)]) {
                    let left = left % CROSSINGS;
                    let right = right % CROSSINGS;
                    *delta += i32::from(first[left] != first[right]);
                    *delta -= i32::from(second[left] != second[right]);
                }
            }
        }
    }
    let (&(span, _), _) = differences
        .iter()
        .find(|(_, totals)| totals.iter().any(|&delta| delta != 0))
        .expect("no distinguishing triple");
    span
}

fn main() {
    let first = [
        false, true, false, true, true, true, false, false, false, false,
    ];
    let second = [
        false, false, false, false, true, true, true, false, true, false,
    ];
    let mut families = 0;
    let mut widest = (0, 0);
    for a in 1..=42 {
        for c in 1..=685 {
            let endpoints = endpoint_word(a, c);
            let sites: Vec<_> = (0..PERIOD)
                .filter(|&i| endpoints[i] != endpoints[(i + 1) % PERIOD])
                .collect();
            let sites: [usize; CROSSINGS] = sites.try_into().expect("ten crossings");
            check_pair_law(&sites, first, second);
            let span = separating_span(&sites, first, second);
            assert_eq!(span, (a + c).min(HALF - 2 * (a + c)));
            if span > widest.0 {
                widest = (span, 0);
            }
            if span == widest.0 {
                widest.1 += 1;
            }
            assert_eq!(span == 486, a + c == 486);
            if (a, c) == (32, 335) {
                assert_eq!(2 * span, 734);
            }
            families += 1;
        }
    }
    assert_eq!(families, 28_770);
    assert_eq!(widest, (486, 42));
    println!(
        "Verified {families} exact two-assignment pair laws and their minimum observation spans"
    );
}
