const COVERS: &[(usize, &[(usize, usize)], usize)] = &[
    (9, &[(0, 3), (0, 1), (4, 5), (0, 2)], 7),
    (10, &[(0, 2), (0, 1), (4, 6), (0, 3)], 8),
    (11, &[(0, 1), (5, 6), (4, 7), (0, 3), (0, 2)], 10),
    (12, &[(0, 4), (0, 3), (0, 2), (0, 1), (5, 7)], 12),
];

fn check_cover(cap: usize, edges: &[(usize, usize)], length: usize) {
    assert!(edges
        .iter()
        .all(|&(a, b)| a < b && b <= cap && (a, b) != (0, cap)));
    assert_eq!(edges.iter().map(|&(a, b)| b - a).sum::<usize>(), length);
    for period in 1..=cap {
        let residue = cap % period;
        if residue != 0 {
            assert!(edges.iter().any(|&(a, b)| {
                let (x, y) = (a % period, b % period);
                (x == 0 && y == residue) || (x == residue && y == 0)
            }));
        }
    }
}

fn restrict(w: &[Vec<i128>], period: usize) -> Vec<Vec<i128>> {
    let mut residue_pair = vec![vec![0; period]; period];
    for (i, row) in w.iter().enumerate() {
        for (j, &entry) in row.iter().enumerate() {
            residue_pair[i % period][j % period] += entry;
        }
    }
    let last = period - 1;
    (0..last)
        .map(|i| {
            (0..last)
                .map(|j| {
                    residue_pair[i][j] - residue_pair[i][last] - residue_pair[last][j]
                        + residue_pair[last][last]
                })
                .collect()
        })
        .collect()
}

// The successive pivots of fraction-free elimination are the leading minors.
fn positive_leading_minors(mut matrix: Vec<Vec<i128>>) -> usize {
    let dimension = matrix.len();
    let mut previous = 1;
    for k in 0..dimension {
        let pivot = matrix[k][k];
        assert!(pivot > 0);
        for i in k + 1..dimension {
            for j in k + 1..dimension {
                let numerator = pivot * matrix[i][j] - matrix[i][k] * matrix[k][j];
                assert_eq!(numerator % previous, 0);
                matrix[i][j] = numerator / previous;
            }
        }
        previous = pivot;
    }
    dimension
}

fn off_diagonal_norm(w: &[Vec<i128>]) -> i128 {
    // Form R^T W R for R with rows e_(i+1) - e_i.
    let mut gram_coefficients = vec![vec![0; w.len() + 1]; w.len() + 1];
    for (i, row) in w.iter().enumerate() {
        for (j, &entry) in row.iter().enumerate() {
            gram_coefficients[i][j] += entry;
            gram_coefficients[i + 1][j] -= entry;
            gram_coefficients[i][j + 1] -= entry;
            gram_coefficients[i + 1][j + 1] += entry;
        }
    }
    gram_coefficients
        .iter()
        .enumerate()
        .map(|(i, row)| {
            row.iter()
                .enumerate()
                .filter(|(j, _)| *j != i)
                .map(|(_, x)| x.abs())
                .sum::<i128>()
        })
        .sum()
}

fn main() {
    for (cap, edges, sum) in COVERS {
        check_cover(*cap, edges, *sum);
        println!(
            "P={cap}: residue-cover length {sum}, ramp margin {}",
            cap - sum
        );
    }
    // At P=12 the leading coefficient vanishes. The cusp correction has
    // the sign of log(product(length^length) / 12^12).
    let (_, edges, _) = COVERS[3];
    let product = edges
        .iter()
        .map(|(a, b)| {
            let length = b - a;
            (length as u128).pow(length as u32)
        })
        .product::<u128>();
    assert!(product < 12_u128.pow(12));

    let mut input = include_str!("increment-witnesses.txt")
        .split_whitespace()
        .map(|token| token.parse::<i128>().expect("integer certificate field"));
    let mut checked = 0;
    for cap in 12..=16 {
        assert_eq!(input.next(), Some(cap as i128));
        let named_trace = input.next().expect("certificate trace");
        let named_norm = input.next().expect("certificate coefficient norm");
        let witness: Vec<Vec<i128>> = (0..cap)
            .map(|_| {
                (0..cap)
                    .map(|_| input.next().expect("matrix entry"))
                    .collect()
            })
            .collect();

        for (i, row) in witness.iter().enumerate() {
            for (j, &entry) in row.iter().enumerate() {
                assert_eq!(entry, witness[j][i]);
            }
        }

        let trace: i128 = witness.iter().enumerate().map(|(i, row)| row[i]).sum();
        let norm = off_diagonal_norm(&witness);
        assert_eq!(trace, named_trace);
        assert_eq!(norm, named_norm);
        assert!(trace < 0 && norm > 0);
        let minors: usize = (2..=cap)
            .map(|p| positive_leading_minors(restrict(&witness, p)))
            .sum();
        checked += minors;
        println!(
            "P={cap}: trace {trace}, ordered off-diagonal norm {norm}, {minors} positive minors"
        );
    }
    assert!(input.next().is_none());
    assert_eq!(checked, 460);
}
