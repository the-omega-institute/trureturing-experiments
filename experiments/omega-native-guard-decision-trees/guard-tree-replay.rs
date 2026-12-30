//! Exact finite checks for signed native guard decision trees.
use std::collections::{BTreeMap, BTreeSet};

type Quaternion = [i64; 4];
type Matrix = [i64; 16]; // Twice the integer or half-entry operator.
const DIMENSION: usize = 4;

fn hamilton([s, x, y, z]: Quaternion, [t, i, j, k]: Quaternion) -> Quaternion {
    [
        s * t - x * i - y * j - z * k,
        s * i + x * t + y * k - z * j,
        s * j - x * k + y * t + z * i,
        s * k + x * j - y * i + z * t,
    ]
}

fn bilateral(a: Quaternion, [s, x, y, z]: Quaternion) -> Matrix {
    let conjugate = [s, -x, -y, -z];
    std::array::from_fn(|index| {
        let basis = std::array::from_fn(|j| i64::from(j == index % DIMENSION));
        let numerator = hamilton(hamilton(a, basis), conjugate)[index / DIMENSION];
        assert_eq!(numerator % 2, 0);
        numerator / 2
    })
}

fn multiply(a: Matrix, b: Matrix) -> Matrix {
    std::array::from_fn(|index| {
        let row = index / DIMENSION;
        let column = index % DIMENSION;
        let numerator: i64 = (0..DIMENSION)
            .map(|inner| a[DIMENSION * row + inner] * b[DIMENSION * inner + column])
            .sum();
        assert_eq!(numerator % 2, 0);
        numerator / 2
    })
}

fn apply_numerator(a: Matrix, input: Quaternion) -> Quaternion {
    std::array::from_fn(|row| {
        (0..DIMENSION)
            .map(|column| a[DIMENSION * row + column] * input[column])
            .sum()
    })
}

fn gcd(mut a: i64, mut b: i64) -> i64 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

fn content(input: Quaternion) -> i64 {
    input.into_iter().fold(0, gcd)
}

fn divisors(value: i64) -> impl Iterator<Item = i64> {
    assert!(value > 0);
    (1..=value).filter(move |divisor| value % divisor == 0)
}

struct Group {
    matrices: Vec<Matrix>,
    // Letters store their indices in matrices. Identity is also an allowed rule.
    letters: Vec<usize>,
    products: Vec<Vec<usize>>,
    identity: usize,
    minus_identity: usize,
}

impl Group {
    fn new() -> Self {
        let mut units: Vec<Quaternion> = (0..16)
            .map(|bits| std::array::from_fn(|j| if bits & (1 << j) == 0 { -1 } else { 1 }))
            .collect();
        let alphabet: Vec<_> = units.iter().copied().filter(|unit| unit[0] == 1).collect();
        units.extend((0..DIMENSION).flat_map(|axis| {
            [-2, 2].map(move |sign| std::array::from_fn(|j| if j == axis { sign } else { 0 }))
        }));
        let matrices: Vec<_> = units
            .iter()
            .flat_map(|&a| units.iter().map(move |&b| bilateral(a, b)))
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        let ids: BTreeMap<_, _> = matrices.iter().enumerate().map(|(i, &m)| (m, i)).collect();
        let identity = ids[&bilateral([2, 0, 0, 0], [2, 0, 0, 0])];
        let minus_identity = ids[&matrices[identity].map(|entry| -entry)];
        let mut letters: Vec<_> = alphabet
            .iter()
            .flat_map(|&a| alphabet.iter().map(move |&b| bilateral(a, b)))
            .map(|m| ids[&m])
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        assert_eq!(letters.len(), 64);
        letters.push(identity);
        assert_eq!(matrices.len(), 288);
        let products = matrices
            .iter()
            .map(|&a| matrices.iter().map(|&b| ids[&multiply(a, b)]).collect())
            .collect();
        Self {
            matrices,
            letters,
            products,
            identity,
            minus_identity,
        }
    }

    fn padded_layers(&self, horizon: usize) -> Vec<Vec<usize>> {
        let mut layers = vec![vec![self.identity]];
        for tick in 1..=horizon {
            let previous = &layers[tick - 1];
            let next = self
                .letters
                .iter()
                .flat_map(|&g| previous.iter().map(move |&prefix| self.products[g][prefix]))
                .collect::<BTreeSet<_>>();
            layers.push(next.into_iter().collect());
        }
        layers
    }
}

type Mask = u64;

#[derive(Clone, Copy)]
struct Row {
    gate: usize,
    next: usize,
    divisor: i64,
    enabled: Mask,
}

struct Edge {
    row: Row,
    child: Vec<Edge>,
}

struct Problem {
    // Choices are computed from coordinate gcds of twice the actual payload.
    rows: Vec<Vec<Row>>,
    acceptable: Vec<Mask>,
    count: usize,
}

impl Problem {
    fn new(
        group: &Group,
        inputs: &[Quaternion],
        acceptable_at: impl Fn(usize, usize) -> bool,
    ) -> Self {
        assert!(!inputs.is_empty() && inputs.len() < Mask::BITS as usize);
        let contents: Vec<Vec<i64>> = group
            .matrices
            .iter()
            .map(|&m| {
                inputs
                    .iter()
                    .map(|&x| content(apply_numerator(m, x)))
                    .collect()
            })
            .collect();
        let rows = group
            .matrices
            .iter()
            .enumerate()
            .map(|(prefix, _)| {
                let mut rows = Vec::new();
                for &gate in &group.letters {
                    let next = group.products[gate][prefix];
                    let thresholds: BTreeSet<_> =
                        contents[next].iter().copied().flat_map(divisors).collect();
                    for divisor in thresholds {
                        let enabled = contents[next]
                            .iter()
                            .enumerate()
                            .fold(0, |mask, (i, value)| {
                                mask | if value % divisor == 0 { 1 << i } else { 0 }
                            });
                        rows.push(Row {
                            gate,
                            next,
                            divisor,
                            enabled,
                        });
                    }
                }
                rows
            })
            .collect();
        let acceptable = group
            .matrices
            .iter()
            .enumerate()
            .map(|(total, _)| {
                inputs.iter().enumerate().fold(0, |mask, (i, _)| {
                    mask | if acceptable_at(i, total) { 1 << i } else { 0 }
                })
            })
            .collect();
        Self {
            rows,
            acceptable,
            count: inputs.len(),
        }
    }

    fn whole(&self) -> Mask {
        (1 << self.count) - 1
    }

    fn solve(&self, prefix: usize, depth: usize, mut remainder: Mask) -> Option<Vec<Edge>> {
        if depth == 0 {
            return (remainder & !self.acceptable[prefix] == 0).then(Vec::new);
        }
        let mut tree = Vec::new();
        while remainder != 0 {
            let edge = self.rows[prefix].iter().find_map(|&row| {
                let served = row.enabled & remainder;
                if served == 0 {
                    return None;
                }
                self.solve(row.next, depth - 1, served)
                    .map(|child| Edge { row, child })
            })?;
            remainder &= !edge.row.enabled;
            tree.push(edge);
        }
        Some(tree)
    }

    // A deliberately exhaustive order search for small problems.
    fn exhaustive(&self, prefix: usize, depth: usize, remainder: Mask) -> bool {
        if remainder == 0 {
            return true;
        }
        if depth == 0 {
            return remainder & !self.acceptable[prefix] == 0;
        }
        self.rows[prefix].iter().rev().any(|row| {
            let served = remainder & row.enabled;
            served != 0
                && self.exhaustive(row.next, depth - 1, served)
                && self.exhaustive(prefix, depth, remainder & !served)
        })
    }
}

struct Rule {
    gate: usize,
    numerator: i64,
    denominator: i64,
}

impl Rule {
    fn apply(&self, input: Quaternion, group: &Group) -> Option<Quaternion> {
        let vector = apply_numerator(group.matrices[self.gate], input).map(|v| v * self.numerator);
        let denominator = self.denominator * 2;
        vector
            .iter()
            .all(|value| value % denominator == 0)
            .then(|| vector.map(|value| value / denominator))
    }
}

fn next_prime(next: &mut i64, avoided: &[i64]) -> i64 {
    loop {
        *next += 1;
        let candidate = *next;
        if (2..)
            .take_while(|d| d * d <= candidate)
            .all(|d| candidate % d != 0)
            && avoided.iter().all(|value| value % candidate != 0)
        {
            return candidate;
        }
    }
}

fn compile(
    tree: &[Edge],
    prime: i64,
    incoming_divisor: i64,
    next: &mut i64,
    avoided: &[i64],
    rules: &mut Vec<Rule>,
) {
    for edge in tree {
        let child_prime = next_prime(next, avoided);
        rules.push(Rule {
            gate: edge.row.gate,
            numerator: incoming_divisor * child_prime,
            denominator: edge.row.divisor * prime,
        });
        compile(
            &edge.child,
            child_prime,
            edge.row.divisor,
            next,
            avoided,
            rules,
        );
    }
}

fn run(
    group: &Group,
    rules: &[Rule],
    input: Quaternion,
    prime: i64,
    horizon: usize,
    allowed: impl Fn(Quaternion) -> bool,
) {
    let mut state = input.map(|v| prime * v);
    for _ in 0..horizon {
        state = rules
            .iter()
            .find_map(|row| row.apply(state, group))
            .expect("early halt");
    }
    // Remove the final positive content to compare signed rays. All legal
    // totals preserve the input squared norm, so this is exact readout.
    assert!(allowed(state.map(|v| v / content(state))));
}

fn signed_primitive(vector: Quaternion) -> Quaternion {
    let divisor = content(vector);
    vector.map(|v| v / divisor)
}

fn replay_full_norm_36_shell(group: &Group) {
    let u = [1, 1, 1, 1];
    let u_bar = [1, -1, -1, -1];
    let gate = |a, b| group.matrices.binary_search(&bilateral(a, b)).unwrap();
    let plus = gate(u, u_bar);
    let minus = gate(u_bar, u);
    let zero = gate(u, u);
    // Gate, threshold, and the three primes Q, q, r in (25).
    let branches = [
        (plus, 6, 7, 29, 53),
        (minus, 6, 11, 31, 59),
        (zero, 6, 13, 37, 61),
        (plus, 2, 17, 41, 67),
        (minus, 2, 19, 43, 71),
        (zero, 2, 23, 47, 73),
    ];
    let mut rules = Vec::new();
    for &(_, threshold, entry, middle, last) in &branches {
        rules.push(Rule {
            gate: group.identity,
            numerator: 2 * middle * threshold,
            denominator: entry,
        });
        rules.push(Rule {
            gate: group.identity,
            numerator: last,
            denominator: middle,
        });
    }
    for &(gate, threshold, entry, _, _) in &branches {
        rules.push(Rule {
            gate,
            numerator: entry,
            denominator: 5 * threshold,
        });
    }
    let mut counts = [0; 6];
    for s in -6..=6 {
        for i in -6..=6 {
            for j in -6..=6 {
                for k in -6..=6 {
                    let input: Quaternion = [s, i, j, k];
                    if input.iter().map(|value| value * value).sum::<i64>() != 36 {
                        continue;
                    }
                    let divisor = content(input);
                    let product = input
                        .map(|value| value / divisor)
                        .into_iter()
                        .product::<i64>();
                    let bit_plus = product.rem_euclid(4) == 1;
                    let branch = match divisor {
                        3 => usize::from(!bit_plus),
                        6 => 2,
                        1 => 3 + usize::from(!bit_plus),
                        2 => 5,
                        _ => panic!("unexpected content {divisor}"),
                    };
                    counts[branch] += 1;
                    let (gate, threshold, entry, middle, last) = branches[branch];
                    let raw = apply_numerator(group.matrices[gate], input);
                    assert!(raw.iter().all(|&value| value % (2 * threshold) == 0));
                    let states = [
                        raw.map(|value| value * entry / (2 * threshold)),
                        raw.map(|value| value * middle),
                        raw.map(|value| value * last),
                    ];
                    let mut state = input.map(|value| 5 * value);
                    for (row, expected) in [12 + branch, 2 * branch, 2 * branch + 1]
                        .into_iter()
                        .zip(states)
                    {
                        let selected = rules.iter().enumerate().find_map(|(index, rule)| {
                            rule.apply(state, group).map(|output| (index, output))
                        });
                        assert_eq!(selected, Some((row, expected)));
                        state = expected;
                    }
                }
            }
        }
    }
    assert_eq!(counts, [8, 8, 8, 96, 96, 96]);
    println!("Replayed all 312 signed norm-36 inputs through the literal 18-row table");
}

// Independent census by first differing original letter. The distinguishing
// letter's twice-image must have larger content on the earlier branch.
fn pair_census(
    group: &Group,
    horizon: usize,
    layers: &[Vec<usize>],
    inputs: [Quaternion; 2],
) -> Vec<bool> {
    let size = group.matrices.len();
    let mut pairs = vec![false; size * size];
    for &total in &layers[horizon] {
        pairs[total * size + total] = true;
    }
    let contents: Vec<_> = group
        .matrices
        .iter()
        .map(|&matrix| inputs.map(|x| content(apply_numerator(matrix, x))))
        .collect();
    'split: for first in 1..=horizon {
        for &prefix in &layers[first - 1] {
            for &g_plus in &group.letters {
                let plus = group.products[g_plus][prefix];
                for &g_minus in &group.letters {
                    let minus = group.products[g_minus][prefix];
                    if contents[plus][0] <= contents[plus][1]
                        && contents[minus][1] <= contents[minus][0]
                    {
                        continue;
                    }
                    for &suffix_plus in &layers[horizon - first] {
                        let a = group.products[suffix_plus][plus];
                        for &suffix_minus in &layers[horizon - first] {
                            let b = group.products[suffix_minus][minus];
                            pairs[a * size + b] = true;
                        }
                    }
                    if pairs.iter().all(|&present| present) {
                        break 'split;
                    }
                }
            }
        }
    }
    pairs
}

fn main() {
    let group = Group::new();
    let layers = group.padded_layers(3);
    assert_eq!(
        layers.iter().map(Vec::len).collect::<Vec<_>>(),
        [1, 65, 287, 288]
    );
    let pair_inputs = [[1, 1, 1, 1], [-1, 1, 1, 1]];
    let size = group.matrices.len();
    let mut census = Vec::new();
    for horizon in 1..=3 {
        let pairs = pair_census(&group, horizon, &layers, pair_inputs);
        let count = pairs.iter().filter(|&&hit| hit).count();
        assert_eq!(count, [1857, 61697, 82944][horizon - 1]);
        census.push(pairs);
        println!("Norm 4, tick {horizon}: {count} ordered operator pairs");
    }

    let plus_matrix = [2, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 2, 0, 2, 0, 0];
    let minus_matrix = [0, 0, 0, 2, 0, 2, 0, 0, -2, 0, 0, 0, 0, 0, -2, 0];
    let index = |matrix| group.matrices.binary_search(&matrix).unwrap();
    let obstruction = [index(plus_matrix), index(minus_matrix)];
    assert!(!census[1][obstruction[0] * size + obstruction[1]]);
    assert!(census[2][obstruction[0] * size + obstruction[1]]);

    let mut pairs_to_check = vec![obstruction, [group.identity; 2], [group.minus_identity; 2]];
    pairs_to_check.extend((0..85).map(|i| [(i * 37 + 11) % size, (i * 103 + 31) % size]));
    let mut checks = 0;
    let mut exhaustive_checks = 0;
    for targets in pairs_to_check {
        let problem = Problem::new(&group, &pair_inputs, |profile, total| {
            total == targets[profile]
        });
        for horizon in 1..=3 {
            let actual = problem.solve(group.identity, horizon, problem.whole());
            let expected = census[horizon - 1][targets[0] * size + targets[1]];
            assert_eq!(actual.is_some(), expected);
            checks += 1;
            if horizon <= 2 {
                assert_eq!(
                    problem.exhaustive(group.identity, horizon, problem.whole()),
                    expected
                );
                exhaustive_checks += 1;
            }
        }
    }
    println!("Compared greedy peeling with the pair census in {checks} cases and exhaustive orders in {exhaustive_checks}");

    let norm_36 = [
        [5, 3, 1, 1],
        [-5, 3, 1, 1],
        [4, 4, 2, 0],
        [3, 3, 3, 3],
        [-3, 3, 3, 3],
        [6, 0, 0, 0],
    ];
    let targets = [
        obstruction[0],
        obstruction[1],
        group.minus_identity,
        78,
        97,
        group.identity,
    ];
    let problem = Problem::new(&group, &norm_36, |profile, total| total == targets[profile]);
    let tree = problem
        .solve(group.identity, 3, problem.whole())
        .expect("norm-36 split");
    let second = Problem::new(&group, &[norm_36[0]], |_, total| total == group.identity);
    let second_tree = second
        .solve(group.identity, 3, second.whole())
        .expect("second launch");
    let avoided = [36];
    let mut next = 100;
    let prime = next_prime(&mut next, &avoided);
    let another_prime = next_prime(&mut next, &avoided);
    let mut rules = Vec::new();
    compile(&tree, prime, 2, &mut next, &avoided, &mut rules);
    compile(
        &second_tree,
        another_prime,
        2,
        &mut next,
        &avoided,
        &mut rules,
    );
    for (profile, input) in norm_36.into_iter().enumerate() {
        let target = signed_primitive(apply_numerator(group.matrices[targets[profile]], input));
        run(&group, &rules, input, prime, 3, |readout| readout == target);
    }
    run(&group, &rules, norm_36[0], another_prime, 3, |readout| {
        readout == norm_36[0]
    });
    println!(
        "Six norm-36 profiles and an independent second launch replayed under one ordered table"
    );
    replay_full_norm_36_shell(&group);

    let repeated = Problem::new(&group, &[pair_inputs[0]; 2], |profile, total| {
        total == [group.identity, group.minus_identity][profile]
    });
    assert!(repeated
        .solve(group.identity, 3, repeated.whole())
        .is_none());
    assert!(repeated.solve(group.identity, 0, 1).is_some());
    println!("Conflicting repeated input requires separate launch labels");

    let mixed_inputs = [[1, 0, 0, 0], [3, 0, 0, 0]];
    let mixed_targets = [group.identity, group.minus_identity];
    let problem = Problem::new(&group, &mixed_inputs, |profile, total| {
        total == mixed_targets[profile]
    });
    assert!(problem.solve(group.identity, 0, problem.whole()).is_none());
    let mixed_tree = problem
        .solve(group.identity, 3, problem.whole())
        .expect("different norms split at content three");
    let mixed_prime = next_prime(&mut next, &avoided);
    let mut mixed_rules = Vec::new();
    compile(
        &mixed_tree,
        mixed_prime,
        2,
        &mut next,
        &avoided,
        &mut mixed_rules,
    );
    for (input, target) in mixed_inputs.into_iter().zip(mixed_targets) {
        let expected = signed_primitive(apply_numerator(group.matrices[target], input));
        run(&group, &mixed_rules, input, mixed_prime, 3, |actual| {
            actual == expected
        });
    }
    println!("Mixed norms 1 and 9 replay with one shared launch prime");
}
