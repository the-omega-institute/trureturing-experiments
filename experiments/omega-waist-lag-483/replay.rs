const PERIOD: usize = 1458;
const FOLD: usize = PERIOD / 2;
const HORIZON: usize = 483;
const STATES: usize = 1 << 9;
const STATE_MASK: usize = STATES - 1;
const SHAPES: [[usize; 3]; 3] = [[0, 1, 2], [0, 1, 3], [0, 2, 3]];

fn marked(window: usize, shape: [usize; 3]) -> bool {
    let mask = shape.iter().fold(0, |mask, &lag| mask | (1 << lag));
    window & mask == mask && (1..=6).all(|offset| (window >> offset) & mask != mask)
}

fn score(window: usize) -> i32 {
    let bit = |lag| ((window >> lag) & 1_usize) as i32;
    bit(0) * (2 * (bit(1) + bit(2) + bit(3)) - bit(4) - bit(5) - bit(6) - 2 * bit(7) - 1)
}

fn edges() -> impl Iterator<Item = (usize, usize, i32)> {
    (0..2 * STATES).map(|window| {
        let marks = SHAPES
            .iter()
            .filter(|&&shape| marked(window, shape))
            .count() as i32;
        (
            window >> 1,
            window & STATE_MASK,
            17 * marks - 3 * score(window),
        )
    })
}

fn check_local_inequality() {
    let mut potential = [0_i32; STATES];
    let stable = (1..=STATES).find(|_| {
        let mut next = potential;
        for (u, v, cost) in edges() {
            next[v] = next[v].min(potential[u] + cost);
        }
        let unchanged = next == potential;
        potential = next;
        unchanged
    });
    assert_eq!(stable, Some(26));
    let reduced: Vec<_> = edges()
        .map(|(u, v, cost)| cost + potential[u] - potential[v])
        .collect();
    assert_eq!(reduced.len(), 1024);
    assert_eq!(reduced.iter().min(), Some(&0));
    assert_eq!(reduced.iter().max(), Some(&27));
    assert_eq!(reduced.iter().filter(|&&value| value == 0).count(), 565);
    assert_eq!(reduced.iter().sum::<i32>(), 3318);
    println!("Verified 1024 transitions: 3F <= 17G");
}

fn check_overlap_bound() {
    let fold = FOLD as i64;
    let horizon = HORIZON as i64;
    let radius = PERIOD - HORIZON - 1 - FOLD;
    let distance = |i: i64| {
        let j = i.rem_euclid(fold);
        j.min(fold - j)
    };
    let h: [i64; FOLD] =
        std::array::from_fn(|i| distance(i as i64 + 120) - distance(i as i64 - 120));
    assert_eq!(h.iter().sum::<i64>(), 0);
    let q: [i64; FOLD] = std::array::from_fn(|j| (0..FOLD).map(|i| h[i] * h[(i + j) % FOLD]).sum());
    assert!(q.iter().all(|&v| v <= q[0]));

    let missing = |c: i64| 2912 - c * (2 * horizon - 111 - c);
    assert!((4..=fold - 56).all(|c| missing(c) < 0));
    let fixed = 56 * q[0] + 8 * (1..=6).map(|j| (7 - j as i64) * q[j]).sum::<i64>();
    let near = q[0] + 2 * q[1..=radius].iter().sum::<i64>();
    let upper = fixed + missing(3) * q[0] - 3 * near;
    assert_eq!(
        (radius, missing(3), q[0], fixed, near),
        (245, 356, 23558480, 5275602752, 4662115360)
    );
    assert_eq!(upper, -323924448);

    for c in 0..=2 {
        let overlap = |j: i64| c + 4 * (7 - j).max(0);
        let target = 2 * (overlap(1) + overlap(2) + overlap(3))
            - overlap(4)
            - overlap(5)
            - overlap(6)
            - 2 * overlap(7)
            - (56 + c);
        assert_eq!(target, 40);
    }
    println!("Excluded weight 59 by upper bound {upper}; observed overlap cap is two");
}

fn support(ends: [usize; 3], shape: [usize; 3]) -> Vec<usize> {
    let mut ones: Vec<_> = ends
        .iter()
        .flat_map(|&end| shape.iter().map(move |&lag| (end + PERIOD - lag) % PERIOD))
        .collect();
    ones.sort_unstable();
    ones.dedup();
    ones
}

fn fits_overlap_cap(ones: &[usize]) -> bool {
    let mut counts = [0_u8; HORIZON + 1];
    for (i, &right) in ones.iter().enumerate() {
        for &left in &ones[..i] {
            let distance = right - left;
            let lag = distance.min(PERIOD - distance);
            if (7..=HORIZON).contains(&lag) {
                counts[lag] += 1;
                if counts[lag] > 2 {
                    return false;
                }
            }
        }
    }
    true
}

fn check_simultaneous_marks() {
    let gap = HORIZON + 1;
    let ends: Vec<_> = (gap..=PERIOD - 2 * gap)
        .flat_map(|second| (second + gap..=PERIOD - gap).map(move |third| [0, second, third]))
        .collect();
    assert_eq!(ends.len(), 28);
    let families = SHAPES.map(|shape| {
        ends.iter()
            .map(|&placement| support(placement, shape))
            .filter(|ones| fits_overlap_cap(ones))
            .collect::<Vec<_>>()
    });
    assert_eq!(families.each_ref().map(Vec::len), [19, 27, 27]);
    let mut checks = [0; 3];
    for (index, (i, j)) in [(0, 1), (0, 2), (1, 2)].into_iter().enumerate() {
        for a in &families[i] {
            for b in &families[j] {
                for shift in 0..PERIOD {
                    let mut union = a.clone();
                    union.extend(b.iter().map(|&site| (site + shift) % PERIOD));
                    union.sort_unstable();
                    union.dedup();
                    assert!(
                        !fits_overlap_cap(&union),
                        "feasible union: {i}/{j}, {union:?}"
                    );
                    checks[index] += 1;
                }
            }
        }
    }
    assert_eq!(checks, [747954, 747954, 1062882]);
    println!("Three-mark families: [19, 27, 27]; union checks: {checks:?}; survivors: 0");
    let marks = 3 + 2 + 2;
    assert!(3 * 40 > 17 * marks);
    println!("F = 40 requires at least eight marks, but at most {marks} can occur");
}

fn main() {
    check_local_inequality();
    check_overlap_bound();
    check_simultaneous_marks();
}
