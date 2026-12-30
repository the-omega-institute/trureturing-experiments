use std::collections::{BTreeMap, BTreeSet};

type Quaternion = [i64; 4];
type Action = (Quaternion, Quaternion);

const BASIS: [Quaternion; 4] = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];
const STATES: [Quaternion; 4] = [[0, 1, 2, -3], [0, -2, 3, 1], [2, 1, 3, 0], [-2, 1, 3, 0]];
const TARGETS: [Quaternion; 4] = [STATES[1], STATES[0], STATES[3], STATES[2]];
const IDENTITY: Action = ([2, 0, 0, 0], [2, 0, 0, 0]);
const DIRECTION: Quaternion = [0, 3, -1, -4];

fn product([s, x, y, z]: Quaternion, [t, i, j, k]: Quaternion) -> Quaternion {
    [
        s * t - x * i - y * j - z * k,
        s * i + x * t + y * k - z * j,
        s * j - x * k + y * t + z * i,
        s * k + x * j - y * i + z * t,
    ]
}

fn conjugate([s, x, y, z]: Quaternion) -> Quaternion {
    [s, -x, -y, -z]
}

fn numerator((left, right): Action, x: Quaternion) -> Quaternion {
    product(product(left, x), conjugate(right))
}

fn swap_numerator([s, x, y, z]: Quaternion) -> Quaternion {
    let contraction = 3 * x - y - 4 * z;
    [
        -13 * s,
        13 * x - 3 * contraction,
        13 * y + contraction,
        13 * z + 4 * contraction,
    ]
}

fn equal_grade(action: Action) -> bool {
    BASIS
        .iter()
        .all(|&basis| numerator(action, basis).iter().all(|value| value % 4 == 0))
}

fn doubled_units() -> Vec<Quaternion> {
    let mut units = Vec::with_capacity(24);
    for basis in BASIS {
        units.push(basis.map(|value| -2 * value));
        units.push(basis.map(|value| 2 * value));
    }
    for bits in 0..16 {
        units.push(std::array::from_fn(|index| {
            if bits & (1 << index) == 0 {
                -1
            } else {
                1
            }
        }));
    }
    units
}

fn gcd(a: i64, b: i64) -> i64 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}

fn normalize_row(mut row: Quaternion) -> Quaternion {
    let common = row.into_iter().fold(0, gcd);
    if common != 0 {
        for entry in &mut row {
            *entry /= common;
        }
        if row.iter().find(|&&entry| entry != 0).unwrap() < &0 {
            row = row.map(|entry| -entry);
        }
    }
    row
}

fn nullspace_equations(action: Action) -> Vec<Quaternion> {
    let columns = BASIS.map(|basis| {
        let native = numerator(action, basis);
        let target = swap_numerator(basis);
        std::array::from_fn::<_, 4, _>(|index| 13 * native[index] - 4 * target[index])
    });
    let mut rows: [Quaternion; 4] = std::array::from_fn(|row| columns.map(|column| column[row]));
    let mut rank = 0;
    for column in 0..4 {
        let Some(pivot) = (rank..4).find(|&row| rows[row][column] != 0) else {
            continue;
        };
        rows.swap(rank, pivot);
        rows[rank] = normalize_row(rows[rank]);
        let pivot = rows[rank];
        for (row, values) in rows.iter_mut().enumerate() {
            if row != rank && values[column] != 0 {
                let coefficient = values[column];
                *values = normalize_row(std::array::from_fn(|index| {
                    pivot[column] * values[index] - coefficient * pivot[index]
                }));
            }
        }
        rank += 1;
    }
    rows[..rank].to_vec()
}

fn verify_action_locus() {
    let units = doubled_units();
    let witness = [0, -5, 3, 2];
    assert_eq!(swap_numerator(witness), [0, 13, 13, -78]);
    let mut planes = BTreeSet::new();
    let mut ranks = BTreeMap::new();
    let mut supports = BTreeMap::new();
    let mut single_letter_supports = BTreeMap::new();
    for &a in &units {
        for &b in &units {
            let doubled = product(a, b);
            assert!(doubled.iter().all(|value| value % 2 == 0));
            assert!(units.contains(&doubled.map(|value| value / 2)));
            let action = (a, b);
            if action > (a.map(|value| -value), b.map(|value| -value)) {
                continue;
            }
            let equations = nullspace_equations(action);
            let trace_difference: i64 = (1..4).map(|i| DIRECTION[i] * (a[i] + b[i])).sum();
            assert_eq!(equations.len(), if trace_difference == 0 { 2 } else { 4 });
            *ranks
                .entry((equal_grade(action), equations.len()))
                .or_insert(0) += 1;
            if equations.len() == 2 {
                assert!(planes.insert(equations));
            }
            let hit = (0..4).fold(0_u8, |mask, index| {
                if numerator(action, STATES[index]) == TARGETS[index].map(|value| 4 * value) {
                    mask | (1 << index)
                } else {
                    mask
                }
            });
            *supports.entry(hit).or_insert(0) += 1;
            if a[0] == b[0] && a[0].abs() == 1 {
                *single_letter_supports.entry(hit).or_insert(0) += 1;
            }
            assert_ne!(numerator(action, witness), [0, 4, 4, -24]);
        }
    }
    assert_eq!(planes.len(), 45);
    assert_eq!(
        ranks,
        BTreeMap::from([
            ((false, 2), 30),
            ((false, 4), 162),
            ((true, 2), 15),
            ((true, 4), 81)
        ])
    );
    assert_eq!(
        supports,
        BTreeMap::from([(0, 277), (1, 3), (2, 3), (4, 2), (8, 2), (12, 1)])
    );
    assert_eq!(
        single_letter_supports,
        BTreeMap::from([(0, 58), (1, 1), (2, 1), (4, 2), (8, 2)])
    );
    println!("288 actions, 45 distinct planes, 15 with the odd-norm guard");
}

#[derive(Clone, Copy)]
struct Rule {
    source: i64,
    destination: i64,
    action: Action,
}

impl Rule {
    fn new(source: i64, destination: i64, action: Action) -> Self {
        assert_eq!(gcd(source, destination), 1);
        assert!(
            action == IDENTITY
                || [action.0, action.1].iter().all(|factor| {
                    factor[0] == 1 && factor.iter().all(|value| value.abs() == 1)
                })
        );
        Self {
            source,
            destination,
            action,
        }
    }

    fn apply(self, x: Quaternion) -> Option<Quaternion> {
        let product = numerator(self.action, x).map(|entry| entry * self.destination);
        let divisor = 4 * self.source;
        product
            .iter()
            .all(|entry| entry % divisor == 0)
            .then(|| product.map(|entry| entry / divisor))
    }
}

fn verify_program(rules: &[Rule], tags: [i64; 4], ticks: usize) {
    for (index, (payload, tag)) in STATES.into_iter().zip(tags).enumerate() {
        let initial = payload.map(|entry| entry * tag);
        let mut x = initial;
        for tick in 1..=2 * ticks {
            let mut enabled = rules.iter().filter_map(|rule| rule.apply(x));
            let next = enabled.next().expect("intended rule");
            assert!(enabled.next().is_none());
            x = next;
            if tick == ticks {
                assert_eq!(x, TARGETS[index].map(|entry| entry * tags[index ^ 1]));
            }
        }
        assert_eq!(x, initial);
    }
}

fn main() {
    verify_action_locus();
    let a = [1, 1, -1, 1];
    let a_inverse = conjugate(a);
    let forward = (a, a);
    let backward = (a_inverse, a_inverse);
    let first = ([1, -1, -1, -1], [1, -1, -1, 1]);
    let second = ([1, 1, -1, -1], [1, -1, 1, 1]);
    let three_tag = [
        Rule::new(3, 11, forward),
        Rule::new(11, 5, IDENTITY),
        Rule::new(5, 13, backward),
        Rule::new(13, 3, IDENTITY),
        Rule::new(7, 17, first),
        Rule::new(17, 7, second),
    ];
    let four_tag = [
        Rule::new(3, 5, forward),
        Rule::new(5, 3, backward),
        Rule::new(7, 11, (a_inverse, a)),
        Rule::new(11, 7, ([1, 1, -1, -1], [1, -1, 1, 1])),
    ];
    verify_program(&three_tag, [3, 5, 7, 7], 2);
    verify_program(&four_tag, [3, 5, 7, 11], 1);
    println!("Three launch tags: two-tick swap and four-tick return; four tags: one-tick swap and two-tick return");
}
