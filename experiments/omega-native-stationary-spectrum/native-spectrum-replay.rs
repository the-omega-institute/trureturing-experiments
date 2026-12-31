use std::collections::{BTreeMap, BTreeSet};

type Row = [i64; 4];
type Matrix = [Row; 4];
const ID: Matrix = [[2, 0, 0, 0], [0, 2, 0, 0], [0, 0, 2, 0], [0, 0, 0, 2]];

fn product(a: Row, b: Row) -> Row {
    let [p, q, r, s] = a;
    let [v, w, x, y] = b;
    [
        p * v - q * w - r * x - s * y,
        p * w + q * v + r * y - s * x,
        p * x - q * y + r * v + s * w,
        p * y + q * x - r * w + s * v,
    ]
}

fn bilateral(a: Row, mut b: Row) -> Matrix {
    for c in &mut b[1..] {
        *c = -*c;
    }
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let mut e = [0; 4];
            e[j] = 1;
            let coordinate = product(product(a, e), b)[i];
            assert_eq!(coordinate % 2, 0);
            coordinate / 2
        })
    })
}

fn compose(a: Matrix, b: Matrix) -> Matrix {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let coordinate: i64 = (0..4).map(|k| a[i][k] * b[k][j]).sum();
            assert_eq!(coordinate % 2, 0);
            coordinate / 2
        })
    })
}

fn transpose(a: Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| a[j][i]))
}

fn diff(a: Matrix, b: Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] - b[i][j]))
}

fn gcd(mut a: i64, mut b: i64) -> i64 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a.abs()
}

fn rank_integer(rows: &mut [Row]) -> usize {
    let mut rank = 0;
    for column in 0..4 {
        let Some(pivot) = (rank..rows.len()).find(|&r| rows[r][column] != 0) else {
            continue;
        };
        rows.swap(rank, pivot);
        let a = rows[rank];
        for row in &mut rows[rank + 1..] {
            let factor = row[column];
            if factor == 0 {
                continue;
            }
            for j in column..4 {
                row[j] = a[column] * row[j] - factor * a[j];
            }
            let g = row.iter().fold(0, |g, &v| gcd(g, v));
            if g > 1 {
                for value in row {
                    *value /= g;
                }
            }
        }
        rank += 1;
    }
    rank
}

struct Field {
    prime: i64,
    beta: i64,
    inverse: Vec<i64>,
}

fn reduce(rows: &mut [Row], field: &Field) -> usize {
    let mut rank = 0;
    for column in 0..4 {
        let Some(pivot) = (rank..rows.len()).find(|&r| rows[r][column] != 0) else {
            continue;
        };
        rows.swap(rank, pivot);
        let a = rows[rank];
        let inv = field.inverse[a[column] as usize];
        for row in &mut rows[rank + 1..] {
            let factor = row[column] * inv % field.prime;
            if factor == 0 {
                continue;
            }
            for j in column..4 {
                row[j] = (row[j] - factor * a[j]).rem_euclid(field.prime);
            }
        }
        rank += 1;
    }
    rank
}

fn power(mut a: i64, mut n: i64, p: i64) -> i64 {
    let mut z = 1;
    while n > 0 {
        if n % 2 == 1 {
            z = z * a % p;
        }
        n /= 2;
        a = a * a % p;
    }
    z
}

fn fields(order: i64) -> Vec<Field> {
    let mut out = Vec::new();
    for prime in 1009.. {
        if (prime - 1) % order != 0 || (2..).take_while(|a| a * a <= prime).any(|a| prime % a == 0)
        {
            continue;
        }
        let root = (2..prime)
            .find(|&root| {
                power(root, order, prime) == 1 && (1..order).all(|k| power(root, k, prime) != 1)
            })
            .expect("primitive root in the prime field");
        let inverse = (0..prime).map(|a| power(a, prime - 2, prime)).collect();
        out.push(Field {
            prime,
            beta: (root + power(root, order - 1, prime)) % prime,
            inverse,
        });
        if out.len() == 3 {
            return out;
        }
    }
    unreachable!()
}

fn residual(a: Matrix, b: Matrix, c: Matrix, f: &Field) -> Matrix {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| (a[i][j] - f.beta * b[i][j] + c[i][j]).rem_euclid(f.prime))
    })
}

fn verify_witnesses(alphabet: &[Matrix]) {
    type Pair = [i64; 2];
    type Payload = [Pair; 4];
    fn orbit(alphabet: &[Matrix], cycle: &[Payload], field: i64, beta_num: Pair, beta_den: i64) {
        let n = cycle.len();
        let mut total = ID;
        for j in 0..n {
            let v = cycle[j];
            let w = cycle[(j + 1) % n];
            let g = alphabet
                .iter()
                .find(|g| {
                    (0..4).all(|i| {
                        (0..2)
                            .all(|k| (0..4).map(|r| g[i][r] * v[r][k]).sum::<i64>() == 2 * w[i][k])
                    })
                })
                .expect("actual transition letter");
            total = compose(*g, total);
            for i in 0..4 {
                let increments: [Pair; 3] = std::array::from_fn(|r| {
                    std::array::from_fn(|k| cycle[(j + r + 1) % n][i][k] - cycle[(j + r) % n][i][k])
                });
                let [x, y, z] = increments;
                assert_eq!(
                    beta_den * (x[0] + z[0]),
                    beta_num[0] * y[0] + field * beta_num[1] * y[1]
                );
                assert_eq!(
                    beta_den * (x[1] + z[1]),
                    beta_num[0] * y[1] + beta_num[1] * y[0]
                );
            }
        }
        assert!(cycle[0] != cycle[1]);
        for i in 0..4 {
            for k in 0..2 {
                assert_eq!(
                    (0..4).map(|j| total[i][j] * cycle[0][j][k]).sum::<i64>(),
                    2 * cycle[0][i][k]
                );
            }
        }
    }
    for (p, beta, cycle) in [
        (2, -2, vec![[0, 1, -1, 0], [0, 0, 1, -1]]),
        (3, -1, vec![[0, 1, -1, 0], [0, 0, 1, -1], [0, -1, 0, 1]]),
        (
            4,
            0,
            vec![[0, 1, 0, 0], [0, 0, 1, 0], [0, -1, 0, 0], [0, 0, -1, 0]],
        ),
        (
            6,
            1,
            vec![
                [0, 1, 1, 0],
                [0, 0, 1, 1],
                [0, -1, 0, 1],
                [0, -1, -1, 0],
                [0, 0, -1, -1],
                [0, 1, 0, -1],
            ],
        ),
    ] {
        assert_eq!(cycle.len(), p);
        let cycle: Vec<Payload> = cycle.iter().map(|v| v.map(|value| [value, 0])).collect();
        orbit(alphabet, &cycle, 0, [beta, 0], 1);
    }
    let a = [2, 0];
    let b = [1, -1];
    let c = [-1, -1];
    let z = [0, 0];
    orbit(
        alphabet,
        &[
            [a, b, c, z],
            [a, c, z, b],
            [b, c, a, z],
            [c, b, z, a],
            [b, z, c, a],
        ],
        5,
        [-1, 1],
        2,
    );
    let a = [-1, 0];
    let b = [-1, 1];
    let c = [1, 0];
    let d = [1, -1];
    orbit(
        alphabet,
        &[
            [a, b, b, c],
            [a, b, c, b],
            [a, b, c, d],
            [a, b, b, a],
            [a, b, d, a],
            [a, b, a, d],
            [a, b, a, b],
            [a, b, d, c],
        ],
        2,
        [0, 1],
        1,
    );
    println!("exact witnesses for orders 2, 3, 4, 5, 6, 8 (quadratic conjugates included)");
}

fn main() {
    let signs = [-1, 1];
    let mut alphabet = vec![ID];
    let mut short = Vec::new();
    for a in signs {
        for b in signs {
            for c in signs {
                short.push([1, a, b, c]);
            }
        }
    }
    let units = short
        .iter()
        .copied()
        .chain(short.iter().map(|a| a.map(|v| -v)))
        .chain((0..4).flat_map(|j| {
            signs.map(|sign| std::array::from_fn(|i| if i == j { 2 * sign } else { 0 }))
        }))
        .collect::<Vec<Row>>();
    for &a in &short {
        for &b in &short {
            alphabet.push(bilateral(a, b));
        }
    }
    let group: Vec<Matrix> = units
        .iter()
        .flat_map(|&a| units.iter().map(move |&b| bilateral(a, b)))
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    assert_eq!(alphabet.iter().collect::<BTreeSet<_>>().len(), 65);
    assert_eq!(group.len(), 288);
    verify_witnesses(&alphabet);
    let index: BTreeMap<_, _> = group.iter().enumerate().map(|(j, g)| (*g, j)).collect();
    let next: Vec<Vec<usize>> = group
        .iter()
        .map(|&g| alphabet.iter().map(|&a| index[&compose(a, g)]).collect())
        .collect();
    let mut remaining = alphabet.iter().copied().collect::<BTreeSet<_>>();
    let mut reps = Vec::new();
    while let Some(g) = remaining.iter().next().copied() {
        reps.push(index[&g]);
        for &k in &group {
            let orbit = compose(compose(k, g), transpose(k));
            assert!(alphabet.contains(&orbit));
            remaining.remove(&orbit);
        }
    }
    assert_eq!(reps.len(), 5);
    for order in [7, 9, 10, 12, 14, 15, 16, 18, 20, 24, 30] {
        let fs = fields(order);
        let mut triples = 0;
        let mut quads = 0;
        let mut misses = 0;
        for &w1 in &reps {
            let a = diff(group[w1], ID);
            for &w2 in &next[w1] {
                let b = diff(group[w2], group[w1]);
                for &w3 in &next[w2] {
                    let c = diff(group[w3], group[w2]);
                    triples += 1;
                    let dg = [a, b, c].concat();
                    let rd = rank_integer(&mut dg.clone());
                    if fs
                        .iter()
                        .any(|f| reduce(&mut residual(a, b, c, f), f) == rd)
                    {
                        continue;
                    }
                    for &w4 in &next[w3] {
                        let d = diff(group[w4], group[w3]);
                        let dg = [a, b, c, d].concat();
                        let rd = rank_integer(&mut dg.clone());
                        quads += 1;
                        if !fs.iter().any(|f| {
                            let mut rows = [residual(a, b, c, f), residual(b, c, d, f)].concat();
                            reduce(&mut rows, f) == rd
                        }) {
                            misses += 1;
                            if misses <= 2 {
                                println!("miss {order} {w1} {w2} {w3} {w4}");
                            }
                        }
                    }
                }
            }
        }
        println!("order {order}: {triples} prefixes, {quads} extensions, {misses} unproved");
        assert_eq!(misses, 0);
    }
}
