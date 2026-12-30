//! Exact bounded replay for first return of signed native integer-guard programs.
use std::collections::{BTreeMap, BTreeSet};

type Vector = [i64; 4];
type Matrix = [Vector; 4]; // Columns of twice the actual matrix.
const BASIS: [Vector; 4] = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];

fn hamilton([s, x, y, z]: Vector, [t, i, j, k]: Vector) -> Vector {
    [
        s * t - x * i - y * j - z * k,
        s * i + x * t + y * k - z * j,
        s * j - x * k + y * t + z * i,
        s * k + x * j - y * i + z * t,
    ]
}

fn divide(vector: Vector, denominator: i64) -> Option<Vector> {
    vector
        .iter()
        .all(|value| value % denominator == 0)
        .then(|| vector.map(|value| value / denominator))
}

fn bilateral(a: Vector, [s, x, y, z]: Vector) -> Matrix {
    // a and b represent twice their respective unit quaternions.
    BASIS.map(|e| divide(hamilton(hamilton(a, e), [s, -x, -y, -z]), 2).unwrap())
}

fn apply_numerator(operator: Matrix, input: Vector) -> Vector {
    std::array::from_fn(|j| (0..4).map(|k| operator[k][j] * input[k]).sum())
}

fn product(a: Matrix, b: Matrix) -> Matrix {
    b.map(|col| divide(apply_numerator(a, col), 2).unwrap())
}

fn inverse(a: Matrix) -> Matrix {
    std::array::from_fn(|j| std::array::from_fn(|k| a[k][j]))
}

fn negate(a: Matrix) -> Matrix {
    a.map(|col| col.map(|value| -value))
}

fn letters() -> Vec<Matrix> {
    let units: Vec<Vector> = (0..8)
        .map(|bits| {
            std::array::from_fn(|j| {
                if j == 0 || bits & (1 << (j - 1)) == 0 {
                    1
                } else {
                    -1
                }
            })
        })
        .collect();
    let mut alphabet = vec![BASIS.map(|e| e.map(|value| 2 * value))];
    alphabet.extend(
        units
            .iter()
            .flat_map(|&a| units.iter().map(move |&b| bilateral(a, b))),
    );
    alphabet.sort_unstable();
    alphabet.dedup();
    assert_eq!(alphabet.len(), 65);
    alphabet
}

fn padded_layers(alphabet: &[Matrix], identity: Matrix) -> Vec<BTreeSet<Matrix>> {
    let mut layers = vec![BTreeSet::from([identity])];
    for _ in 1..=3 {
        let mut layer = BTreeSet::new();
        for &prefix in layers.last().unwrap() {
            for &gate in alphabet {
                layer.insert(product(gate, prefix));
            }
        }
        layers.push(layer);
    }
    layers
}

fn mask(operator: Matrix) -> usize {
    BASIS
        .iter()
        .enumerate()
        .filter(|&(axis, e)| operator[axis] == e.map(|value| -2 * value))
        .map(|(axis, _)| 1 << axis)
        .sum()
}

fn cover_cost<'a>(operators: impl Iterator<Item = &'a Matrix>) -> Option<usize> {
    let mut reached = BTreeMap::from([(0, 0)]);
    let masks: Vec<_> = operators.copied().map(mask).collect();
    for labels in 1..=BASIS.len() {
        let previous: Vec<_> = reached.keys().copied().collect();
        for subset in previous {
            for &m in &masks {
                reached.entry(subset | m).or_insert(labels);
            }
        }
    }
    reached.get(&15).copied()
}

#[derive(Clone, Copy)]
struct Row {
    gate: Matrix,
    numerator: i64,
    denominator: i64,
}

impl Row {
    fn run(self, input: Vector) -> Option<Vector> {
        divide(
            apply_numerator(self.gate, input).map(|value| self.numerator * value),
            2 * self.denominator,
        )
    }
}

fn first_row(table: &[Row], input: Vector) -> (usize, Vector) {
    table
        .iter()
        .enumerate()
        .find_map(|(i, row)| row.run(input).map(|output| (i, output)))
        .expect("the ordered table halted")
}

fn add_cycle(table: &mut Vec<Row>, addresses: &[i64], word: &[Matrix]) {
    assert_eq!(addresses.len(), word.len());
    for (tick, &gate) in word.iter().enumerate() {
        let to = addresses[(tick + 1) % addresses.len()];
        let numerator = if tick + 1 == addresses.len() {
            to
        } else {
            2 * to
        };
        let denominator = if tick == 0 {
            addresses[tick]
        } else {
            2 * addresses[tick]
        };
        table.push(Row {
            gate,
            numerator,
            denominator,
        });
    }
}

fn replay_cycle(table: &[Row], root: Vector, expected: &[(usize, Vector)]) {
    let mut state = root;
    for _ in 0..2 {
        for (tick, &(row, output)) in expected.iter().enumerate() {
            assert_eq!(first_row(table, state), (row, output));
            assert_eq!(output == root, tick + 1 == expected.len());
            state = output;
        }
    }
}

fn verify_mixed_last_node(alphabet: &[Matrix], identity: Matrix, first: Matrix, second: Matrix) {
    let g = bilateral([1, -1, -1, -1], [1, -1, -1, 1]);
    let even = [-1, 0, 0, 1];
    let odd = [1, 0, 0, 0];
    let prefix = product(second, first);
    assert_eq!(apply_numerator(prefix, even), [-2, 0, 0, -2]);
    assert_eq!(apply_numerator(prefix, odd), [2, 0, 0, 0]);
    assert_eq!(apply_numerator(product(g, prefix), odd), [1, 1, -1, -1]);
    assert!(alphabet.iter().all(|&gate| {
        let total = product(gate, prefix);
        apply_numerator(total, even) != even.map(|value| 2 * value)
            || apply_numerator(total, odd) != odd.map(|value| 2 * value)
    }));
    let rows = [
        Row {
            gate: first,
            numerator: 14,
            denominator: 5,
        },
        Row {
            gate: second,
            numerator: 11,
            denominator: 7,
        },
        Row {
            gate: g,
            numerator: 5,
            denominator: 22,
        },
        Row {
            gate: identity,
            numerator: 5,
            denominator: 22,
        },
    ];
    for (input, final_row) in [(even, 2), (odd, 3)] {
        let root = input.map(|value| 5 * value);
        replay_cycle(
            &rows,
            root,
            &[
                (0, apply_numerator(first, input).map(|value| 7 * value)),
                (1, apply_numerator(prefix, input).map(|value| 11 * value)),
                (final_row, root),
            ],
        );
    }
    println!(
        "At the fixed mixed-norm prefix, two distinct terminal rows are necessary and sufficient."
    );
}

fn main() {
    let identity = BASIS.map(|e| e.map(|value| 2 * value));
    let alphabet = letters();
    let layers = padded_layers(&alphabet, identity);
    assert_eq!(
        layers.iter().map(BTreeSet::len).collect::<Vec<_>>(),
        [1, 65, 287, 288]
    );
    assert_eq!(
        layers[1..]
            .iter()
            .map(|layer| cover_cost(layer.iter()))
            .collect::<Vec<_>>(),
        [None, Some(2), Some(1)]
    );

    let u = [1, 1, 1, 1];
    let t = [1, 1, -1, 1];
    let i = [0, 2, 0, 0];
    let a = bilateral(i, i);
    let first = bilateral(t, t);
    let second = bilateral(u, u);
    let prime_first = bilateral([1, -1, -1, -1], t);
    let prime_second = bilateral([1, -1, 1, -1], u);
    let cycles = [
        (a, first, second, [5, 11, 13, 17, 19], &BASIS[2..]),
        (
            negate(a),
            prime_first,
            prime_second,
            [7, 23, 29, 31, 37],
            &BASIS[..2],
        ),
    ];
    let mut two_labels = Vec::new();
    for &(operator, g, j, addresses, _) in &cycles {
        assert_eq!(product(j, g), operator);
        let word = [g, j, identity, inverse(j), inverse(g)];
        assert!(word.iter().all(|gate| alphabet.contains(gate)));
        add_cycle(&mut two_labels, &addresses, &word);
    }
    for (branch, &(operator, g, _, [p, q1, q2, q3, q4], cohort)) in cycles.iter().enumerate() {
        let start = 5 * branch;
        for &x in cohort {
            assert_eq!(apply_numerator(operator, x), x.map(|value| -2 * value));
            let root = x.map(|value| p * value);
            replay_cycle(
                &two_labels,
                root,
                &[
                    (start, apply_numerator(g, x).map(|value| q1 * value)),
                    (start + 1, x.map(|value| -2 * q2 * value)),
                    (start + 2, x.map(|value| -2 * q3 * value)),
                    (start + 3, apply_numerator(g, x).map(|value| q4 * value)),
                    (start + 4, root),
                ],
            );
        }
    }

    let c = second;
    let j = bilateral(u, [1, 1, -1, -1]);
    let k = bilateral(u, [1, -1, 1, -1]);
    assert_eq!(product(k, product(j, c)), negate(identity));
    let word = [c, j, k, inverse(k), inverse(j), inverse(c)];
    assert!(word.iter().all(|gate| alphabet.contains(gate)));
    let mut one_label = Vec::new();
    add_cycle(&mut one_label, &[5, 7, 11, 13, 17, 19], &word);
    for x in BASIS {
        let root = x.map(|value| 5 * value);
        let [a, b, c, d] = x;
        let after_c = [a, d, b, c];
        let after_jc = [-b, d, -c, a];
        replay_cycle(
            &one_label,
            root,
            &[
                (0, after_c.map(|value| 14 * value)),
                (1, after_jc.map(|value| 22 * value)),
                (2, x.map(|value| -26 * value)),
                (3, after_jc.map(|value| 34 * value)),
                (4, after_c.map(|value| 38 * value)),
                (5, root),
            ],
        );
    }
    println!(
        "Antipodal basis, read tick 3: costs infeasible / two / one at return ticks 4 / 5 / 6."
    );
    println!("Executed the two-label and one-label tables for two full cycles per basis input.");
    verify_mixed_last_node(&alphabet, identity, first, second);
}
