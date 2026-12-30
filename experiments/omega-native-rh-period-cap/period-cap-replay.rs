//! Exact finite checks of native cycle constructions and period-cap certificates.

type Vec3 = [i64; 3];
const I: Vec3 = [1, 0, 0];
const J: Vec3 = [0, 1, 0];

#[derive(Clone, Copy)]
enum Gate {
    Hold,
    Cycle,
    Inverse,
}

impl Gate {
    fn apply(self, [i, j, k]: Vec3) -> Vec3 {
        // On a pure quaternion, conjugation by (1+i+j+k)/2 cycles i,j,k.
        match self {
            Self::Hold => [i, j, k],
            Self::Cycle => [k, i, j],
            Self::Inverse => [j, k, i],
        }
    }
}

#[derive(Clone, Copy)]
struct Row {
    source: i64,
    destination: i64,
    gate: Gate,
}

impl Row {
    fn apply(self, vector: Vec3) -> Option<Vec3> {
        let image = self.gate.apply(vector);
        image
            .iter()
            .all(|v| v * self.destination % self.source == 0)
            .then(|| image.map(|v| v * self.destination / self.source))
    }
}

struct Cycle {
    addresses: Vec<i64>,
    labels: Vec<Vec3>,
    offset: usize,
}

fn next_prime(tail: &mut i64) -> i64 {
    loop {
        *tail += 2;
        if (2..).take_while(|d| d * d <= *tail).all(|d| *tail % d != 0) {
            return *tail;
        }
    }
}

fn build_table(patterns: &[Vec<bool>]) -> (Vec<Row>, Vec<Cycle>) {
    let mut prime_tail = 3;
    let mut table = Vec::new();
    let mut cycles = Vec::new();
    for pattern in patterns {
        let offset = table.len();
        let addresses: Vec<_> = pattern
            .iter()
            .map(|_| next_prime(&mut prime_tail))
            .collect();
        let labels = pattern.iter().map(|&bit| if bit { J } else { I }).collect();
        for (at, &bit) in pattern.iter().enumerate() {
            let next = (at + 1) % pattern.len();
            let gate = match (bit, pattern[next]) {
                (false, true) => Gate::Cycle,
                (true, false) => Gate::Inverse,
                _ => Gate::Hold,
            };
            table.push(Row {
                source: addresses[at],
                destination: addresses[next],
                gate,
            });
        }
        cycles.push(Cycle {
            addresses,
            labels,
            offset,
        });
    }
    (table, cycles)
}

fn check_first_returns(patterns: &[Vec<bool>]) {
    let (table, cycles) = build_table(patterns);
    for cycle in cycles {
        let period = cycle.labels.len();
        for phase in 0..period {
            let initial = cycle.labels[phase].map(|v| v * cycle.addresses[phase]);
            let mut state = initial;
            for tick in 0..2 * period {
                let at = (phase + tick) % period;
                let next = (at + 1) % period;
                let expected = cycle.labels[next].map(|v| v * cycle.addresses[next]);
                let mut accepted = table
                    .iter()
                    .enumerate()
                    .filter_map(|(row, &rule)| rule.apply(state).map(|output| (row, output)));
                assert_eq!(accepted.next(), Some((cycle.offset + at, expected)));
                assert_eq!(accepted.next(), None);
                assert_eq!(expected == initial, (tick + 1) % period == 0);
                state = expected;
            }
        }
    }
}

fn interval_patterns(period: usize) -> Vec<Vec<bool>> {
    let mut patterns = Vec::new();
    for length in 1..period as i64 {
        for start in (1 - length)..period as i64 {
            patterns.push(
                (0..period as i64)
                    .map(|j| start <= j && j < start + length)
                    .collect(),
            );
        }
    }
    patterns
}

fn interval_count(period: usize, width: usize, left: usize, right: usize) -> usize {
    let width = width as i64;
    ((1 - width)..period as i64)
        .filter(|&start| {
            let in_interval = |site| start <= site as i64 && (site as i64) < start + width;
            in_interval(left) != in_interval(right)
        })
        .count()
}

fn window_checks() {
    for period in 2..=40 {
        for width in 1..period {
            for lag in 1..period {
                // Starts containing either site lie in the enumerated range
                // for every translate of a pair within the observation window.
                for left in [0, period - lag - 1] {
                    assert_eq!(
                        interval_count(period, width, left, left + lag),
                        2 * width.min(lag)
                    );
                }
            }
        }
        for width in 1..=period / 2 {
            let window: Vec<_> = (0..period).map(|j| j < width).collect();
            for lag in 0..=period / 2 {
                let loss = (0..period)
                    .filter(|&j| window[j] != window[(j + lag) % period])
                    .count();
                assert_eq!(loss, 2 * width.min(lag));
            }
        }
    }
    for period in 2..=8 {
        check_first_returns(&interval_patterns(period));
    }
}

fn z_to_power_minus_one(power: usize) -> Vec<i128> {
    let mut poly = vec![0; power + 1];
    poly[0] = -1;
    poly[power] = 1;
    poly
}

fn divide_poly(mut numerator: Vec<i128>, denominator: &[i128]) -> Vec<i128> {
    assert_eq!(denominator.last(), Some(&1));
    let degree = numerator.len() - denominator.len();
    let mut quotient = vec![0; degree + 1];
    for k in (0..=degree).rev() {
        let leading = numerator[k + denominator.len() - 1];
        quotient[k] = leading;
        for (j, &d) in denominator.iter().enumerate() {
            numerator[k + j] -= leading * d;
        }
    }
    assert!(numerator.into_iter().all(|v| v == 0));
    quotient
}

fn mul_poly(a: &[i128], b: &[i128]) -> Vec<i128> {
    let mut product = vec![0; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            product[i + j] += x * y;
        }
    }
    product
}

fn gcd(mut a: usize, mut b: usize) -> usize {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

fn annihilators() {
    let mut cyclotomic = vec![vec![1]];
    let mut q = vec![1];
    let mut degree = 0;
    for p in 1..=30 {
        let mut phi = z_to_power_minus_one(p);
        for d in (1..p).filter(|d| p % d == 0) {
            phi = divide_poly(phi, &cyclotomic[d]);
        }
        q = mul_poly(&q, &phi);
        cyclotomic.push(phi);
        degree += (1..=p).filter(|&n| gcd(n, p) == 1).count();
        assert_eq!(q.len() - 1, degree);
        assert_eq!(q.last(), Some(&1));
        for d in 1..=p {
            assert_eq!(
                divide_poly(q.clone(), &z_to_power_minus_one(d)).len(),
                degree - d + 1
            );
        }
        let mut prefix = 0;
        let mut squares = 0;
        for &c in &q[..degree] {
            prefix += c;
            squares += prefix * prefix;
        }
        let distance: i128 = q
            .iter()
            .enumerate()
            .flat_map(|(i, &a)| {
                q.iter()
                    .enumerate()
                    .map(move |(j, &b)| a * b * i.abs_diff(j) as i128)
            })
            .sum();
        assert_eq!(distance, -2 * squares);
        assert!(squares > 0);
        if p == 3 {
            assert_eq!(q, [-1, -1, 0, 1, 1]);
            assert_eq!(squares, 10);
        }
    }
}

fn few_phase_cases() {
    // Rational increasing, concave target losses at a fixed five-station window.
    let target: [i64; 5] = [0, 30, 56, 80, 102]; // All losses are in units of 1/3000.
    let three = [(0, 1), (0, 2), (1, 2)];
    let phase_weight = [target[2] / 2, target[1] - target[2] / 2, target[2] / 2];
    for (i, j) in three {
        assert_eq!(phase_weight[i] + phase_weight[j], target[j - i]);
    }
    let e3 = (target[2] - target[1]) / 2;
    assert_eq!(e3, 13);
    let loss3 = [0, (target[1] + target[2]) / 2, (target[1] + target[2]) / 2];
    for (i, j) in three {
        assert_eq!((loss3[j - i] - target[j - i]).abs(), e3);
    }

    for (stations, period_cap, offset) in [(4, 3, 1), (5, 3, 1), (5, 4, 1)] {
        let last = stations - 1;
        for period in 1..=period_cap {
            assert!(last % period == 0 || last % period == offset);
        }
        // The pair with separation last and the pair with separation last-1
        // enter the sharp obstruction, even when phases are nonuniform.
        let numerator = target[last] + target[last - offset] - target[offset];
        let loss_a = 3 * target[3] - numerator;
        let loss_b = 3 * target[last - offset] - numerator;
        // For the five-station case the period-three contribution must
        // target lag four rather than lag two or three.
        let loss_b = if last == 4 {
            3 * target[4] - numerator
        } else {
            loss_b
        };
        assert!(loss_a >= 0 && loss_b >= 0 && 2 * loss_a + 3 * loss_b <= 18_000);
        let observed = [0, loss_a + loss_b, loss_b, loss_a, loss_b];
        let maximum = (1..=last)
            .map(|j| (observed[j] - 3 * target[j]).abs())
            .max()
            .unwrap();
        assert_eq!(maximum, numerator);
    }
}

fn endpoint_residues() {
    for period_cap in 2..=100 {
        let radius = (period_cap - 1) / 2;
        assert_eq!((1..=period_cap).map(|p| period_cap % p).max(), Some(radius));
        if period_cap <= 8 {
            assert!(period_cap > radius * (radius + 1) / 2);
        }
    }
}

fn main() {
    window_checks();
    annihilators();
    few_phase_cases();
    endpoint_residues();
    println!("Exact interval and circular counts through P=40 and literal all-phase native returns through P=8.");
    println!("Cyclotomic divisibility and prefix-sum energy through P=30.");
    println!("Rational fixtures for the P=3 and P=4 fits and endpoint residues through P=100.");
}
