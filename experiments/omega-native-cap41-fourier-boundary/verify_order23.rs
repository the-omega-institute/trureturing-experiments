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

const S: i64 = 1024;
// beta_0 = -2029/1024. All prefix and residual matrices use the same doubled normalization.
const C: i64 = 2029;
const TWO_STEP_COEFF: i64 = 61_440;

fn energy_gram(stack: &[Matrix]) -> Matrix {
    std::array::from_fn(|i| {
        std::array::from_fn(|j| stack.iter().flatten().map(|row| row[i] * row[j]).sum())
    })
}

fn grams(incs: &[Matrix; 4]) -> [[[i128; 4]; 4]; 2] {
    let residuals: [Matrix; 2] = std::array::from_fn(|t| {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| S * (incs[t][i][j] + incs[t + 2][i][j]) + C * incs[t + 1][i][j])
        })
    });
    let two_step: [Matrix; 3] = std::array::from_fn(|t| {
        std::array::from_fn(|i| std::array::from_fn(|j| incs[t][i][j] + incs[t + 1][i][j]))
    });
    let residual = energy_gram(&residuals);
    let denominators = [energy_gram(incs), energy_gram(&two_step)];
    let coefficients = [4, TWO_STEP_COEFF];
    std::array::from_fn(|k| {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                i128::from(residual[i][j] - coefficients[k] * denominators[k][i][j])
            })
        })
    })
}

fn det(q: &[[i128; 4]; 4], rows: u8, mut cols: u8) -> i128 {
    if rows == 0 {
        return 1;
    }
    let i = rows.trailing_zeros() as usize;
    let rest = rows & (rows - 1);
    let mut sign = 1;
    let mut sum = 0;
    let all = cols;
    while cols > 0 {
        let j = cols.trailing_zeros() as usize;
        cols &= cols - 1;
        sum += sign * q[i][j] * det(q, rest, all ^ (1 << j));
        sign = -sign;
    }
    sum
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

    let start = index[&ID];
    let mut total = 0;
    for w1 in reps {
        let a = diff(group[w1], group[start]);
        for &w2 in &next[w1] {
            let b = diff(group[w2], group[w1]);
            for &w3 in &next[w2] {
                let c = diff(group[w3], group[w2]);
                for &w4 in &next[w3] {
                    let d = diff(group[w4], group[w3]);
                    for (case, matrix) in grams(&[a, b, c, d]).iter().enumerate() {
                        assert!(
                            (1..16).all(|subset| det(matrix, subset, subset) >= 0),
                            "case={case}; {w1},{w2},{w3},{w4}"
                        );
                    }
                    total += 1;
                }
            }
        }
    }
    assert_eq!(total, 5 * 65usize.pow(3));
    println!("{total} representative four-letter windows verified for both Gram inequalities.");
}
