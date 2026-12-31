// Exact finite-field certificate for the period-41 cyclic filter.
const PERIOD: usize = 41;
const PRIME: u16 = 11;
const OFFSETS: usize = 6;
const DIMENSION: usize = OFFSETS + 1;
const MONOMIALS: usize = DIMENSION * (DIMENSION + 1) / 2;
const POWERS: [i8; 19] = [
    1, 6, 0, 1, 1, 1, 0, 2, -1, 0, 0, -1, -1, 0, -2, -1, -2, -4, -1,
];
const INVERSE: [u16; 11] = [0, 1, 6, 4, 3, 9, 2, 8, 7, 5, 10];
type Signal = [u16; PERIOD];

fn convolution(left: &Signal, right: &Signal) -> Signal {
    let mut result = [0; PERIOD];
    for (i, a) in left.iter().enumerate() {
        for (j, b) in right.iter().enumerate() {
            let k = (i + j) % PERIOD;
            result[k] = (result[k] + a * b) % PRIME;
        }
    }
    result
}

fn inverse_dipoles() -> [Signal; PERIOD] {
    let mut identity = [0; PERIOD];
    identity[0] = 1;
    let mut unit = identity;
    let mut inverse = identity;
    for (a, exponent) in (2..=20).zip(POWERS) {
        let scalar_inverse = (1..PERIOD).find(|b| a * b % PERIOD == 1).unwrap();
        let mut q = [0; PERIOD];
        let mut u = [0; PERIOD];
        q[..a].fill(1);
        for j in 0..scalar_inverse {
            u[a * j % PERIOD] = 1;
        }
        if exponent < 0 {
            std::mem::swap(&mut q, &mut u);
        }
        for _ in 0..exponent.unsigned_abs() {
            unit = convolution(&unit, &q);
            inverse = convolution(&inverse, &u);
        }
    }

    let mut difference = identity;
    difference[1] = PRIME - 1;
    let filter = convolution(&difference, &unit);
    let mut preimages = [[0; PERIOD]; PERIOD];
    for (distance, image) in preimages.iter_mut().enumerate().skip(1) {
        let mut arc = [0; PERIOD];
        arc[..distance].fill(1);
        *image = convolution(&inverse, &arc);
        let mut dipole = identity;
        dipole[distance] = PRIME - 1;
        assert_eq!(convolution(&filter, image), dipole);
    }
    preimages
}

fn canonical(support: &[usize; OFFSETS]) -> bool {
    let mut gaps = [0; DIMENSION];
    let mut previous = 0;
    for (gap, &point) in gaps.iter_mut().zip(support) {
        *gap = point - previous;
        previous = point;
    }
    gaps[OFFSETS] = PERIOD - previous;
    (1..DIMENSION).all(|rotation| {
        gaps.iter()
            .cmp(gaps[rotation..].iter().chain(&gaps[..rotation]))
            .is_le()
    })
}

fn independent(support: &[usize; OFFSETS], preimages: &[Signal; PERIOD]) -> bool {
    let mut values = [[0; MONOMIALS]; PERIOD];
    for (time, row) in values.iter_mut().enumerate() {
        let mut point = [1; DIMENSION];
        for (entry, &distance) in point[1..].iter_mut().zip(support) {
            *entry = preimages[distance][time];
        }
        let mut column = 0;
        for i in 0..DIMENSION {
            for j in i..DIMENSION {
                row[column] = point[i] * point[j] % PRIME;
                column += 1;
            }
        }
    }

    for column in 0..MONOMIALS {
        let Some(pivot) = (column..PERIOD).find(|&row| values[row][column] != 0) else {
            return false;
        };
        values.swap(column, pivot);
        let pivot_row = values[column];
        let inverse = INVERSE[pivot_row[column] as usize];
        for row in &mut values[column + 1..] {
            let factor = row[column] * inverse % PRIME;
            if factor == 0 {
                continue;
            }
            for j in column + 1..MONOMIALS {
                row[j] = (row[j] + PRIME * PRIME - factor * pivot_row[j]) % PRIME;
            }
        }
    }
    true
}

fn check_supports(
    support: &mut [usize; OFFSETS],
    used: usize,
    next: usize,
    preimages: &[Signal; PERIOD],
) -> usize {
    if used == OFFSETS {
        if !canonical(support) {
            return 0;
        }
        assert!(
            independent(support, preimages),
            "dependent support {support:?}"
        );
        return 1;
    }
    (next..=PERIOD - (OFFSETS - used))
        .map(|point| {
            support[used] = point;
            check_supports(support, used + 1, point + 1, preimages)
        })
        .sum()
}

fn main() {
    for a in 1..PRIME {
        assert_eq!(a * INVERSE[a as usize] % PRIME, 1);
    }
    let count = check_supports(&mut [0; OFFSETS], 0, 1, &inverse_dipoles());
    // Each orbit contributes seven sets containing zero.
    assert_eq!(count * DIMENSION, 3_838_380);
    println!("{count} period-41 support orbits have independent quadrics over F_11.");
}
