use serde_json::{Value, json};

fn reduce(word: impl IntoIterator<Item = i8>) -> Vec<i8> {
    let mut out = Vec::new();
    for x in word {
        if out.last() == Some(&-x) {
            out.pop();
        } else {
            out.push(x);
        }
    }
    out
}
fn substitute(word: &[i8], images: [&[i8]; 2]) -> Vec<i8> {
    let mut mapped = Vec::new();
    for &x in word {
        let image = images[(x.unsigned_abs() - 1) as usize];
        if x > 0 {
            mapped.extend_from_slice(image);
        } else {
            mapped.extend(image.iter().rev().map(|x| -x));
        }
    }
    reduce(mapped)
}
fn character(word: &[i8]) -> i32 {
    word.iter()
        .map(|&x| i32::from(x))
        .sum::<i32>()
        .rem_euclid(5)
}
fn fricke(x: i32, y: i32, z: i32) -> i32 {
    x * x + y * y + z * z - x * y * z - 2
}
pub fn check() -> Value {
    let phi: [&[i8]; 2] = [&[1, 2], &[1]];
    let inverse: [&[i8]; 2] = [&[2], &[-2, 1]];
    let ell = [-2, 1, 1];
    let high = [2, 2, 1];
    let mut count = 0;
    for length in 0..6 {
        for mut index in 0..4usize.pow(length) {
            let word = reduce((0..length).map(|_| {
                let x = [1, -1, 2, -2][index % 4];
                index /= 4;
                x
            }));
            assert_eq!(substitute(&substitute(&word, phi), inverse), word);
            assert_eq!(substitute(&substitute(&word, inverse), phi), word);
            assert_eq!(character(&substitute(&word, phi)), 3 * character(&word) % 5);
            count += 1;
        }
    }
    for word in [
        &ell[..],
        &high,
        &[-1, -1, 2],
        &[-1, -1, -1, 2, 1],
        &[2, 1, 1, 1],
    ] {
        assert_eq!(character(word), 0);
    }
    assert_eq!(substitute(&ell, phi), reduce([-2, 2, 2, 1, 2]));
    assert_eq!(substitute(&high, phi), [1, 1, 1, 2]);
    let mut grid = 0;
    for x in -7..=7 {
        for y in -7..=7 {
            for z in -7..=7 {
                assert_eq!(fricke(x, y, z), fricke(z, x, x * z - y));
                grid += 1;
            }
        }
    }
    json!({"word_tests":count,"fricke_grid_tests":grid})
}
