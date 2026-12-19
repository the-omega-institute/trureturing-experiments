mod field;
use field::Element;

const ZERO: Element = Element(0, 0);
const ONE: Element = Element(1, 0);

fn witness() -> [[Element; 4]; 8] {
    let minus_one = ONE.neg();
    let t = Element(0, 1);
    let s = Element(1, 1);
    [
        [ONE, ZERO, ONE, ZERO],
        [ONE, ZERO, minus_one, ZERO],
        [ZERO, ONE, t, ZERO],
        [ZERO, ONE, t.neg(), ZERO],
        [ONE, ONE, ZERO, ONE],
        [ONE, ONE, ZERO, minus_one],
        [ONE, minus_one, ZERO, s],
        [ONE, minus_one, ZERO, s.neg()],
    ]
}

// Expand a square minor along the least selected row, in increasing column order.
fn minor(matrix: &[[Element; 4]; 8], rows: u8, columns: u8) -> Element {
    if rows == 0 {
        return ONE;
    }
    let row = rows.trailing_zeros() as usize;
    let mut remaining = columns;
    let mut sign = ONE;
    let mut total = ZERO;
    while remaining != 0 {
        let col = remaining.trailing_zeros() as usize;
        let bit = 1 << col;
        let sub = minor(matrix, rows & (rows - 1), columns ^ bit);
        total = total.add(sign.mul(matrix[row][col]).mul(sub));
        sign = sign.neg();
        remaining ^= bit;
    }
    total
}

fn verify(matrix: &[[Element; 4]; 8]) -> Result<(), u8> {
    for rows in 1u8..=u8::MAX {
        let size = rows.count_ones();
        if size > 4 {
            continue;
        }
        let independent = (1u8..16)
            .filter(|cols| cols.count_ones() == size)
            .any(|cols| minor(matrix, rows, cols) != ZERO);
        let expected = !matches!(rows, 0b0000_1111 | 0b1111_0000);
        if independent != expected {
            return Err(rows);
        }
    }
    Ok(())
}

fn main() {
    verify(&witness()).expect("unexpected dependent or independent row set");
    println!("PASS F9: every <=3 row subset independent; exactly AB and CD 4-row minors vanish");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_field_products_and_inverses() {
        let residues = (0..9).map(|v| Element(v % 3, v / 3)).collect::<Vec<_>>();
        for &x in &residues {
            assert_eq!(x.add(x.neg()), ZERO);
            assert_eq!(x.mul(ONE), x);
            assert_eq!(residues.iter().any(|&y| x.mul(y) == ONE), x != ZERO);
            for &y in &residues {
                assert_eq!(x.mul(y), y.mul(x));
                for &z in &residues {
                    assert_eq!(x.mul(y.add(z)), x.mul(y).add(x.mul(z)));
                }
            }
        }
        assert_eq!(Element(0, 1).mul(Element(0, 1)), ONE.neg());
    }

    #[test]
    fn all_row_sets_and_a_damaged_witness() {
        let mut matrix = witness();
        assert_eq!(verify(&matrix), Ok(()));
        matrix[0] = [ZERO; 4];
        assert_eq!(verify(&matrix), Err(1));
    }
}
