mod tables;
mod triangle;

use std::collections::BTreeSet;
use tables::{F32, MAP6, MAP7};
use triangle::intersection;

fn preserved(source: &[u32], images: &[u32]) -> Option<usize> {
    if images.len() != source.len() {
        return None;
    }
    let mut count = 0;
    for c in 2..source.len() {
        for b in 1..c {
            for a in 0..b {
                if intersection(source[a], source[b], source[c]) == 0 {
                    if intersection(images[a], images[b], images[c]) != 0 {
                        return None;
                    }
                    count += 1;
                }
            }
        }
    }
    Some(count)
}

fn distinct(family: &[u32]) -> bool {
    family.iter().collect::<BTreeSet<_>>().len() == family.len()
}

fn embedding(family: &[u32], n: u32, k: u32) -> Option<usize> {
    if !distinct(family) || !family.iter().all(|x| x.count_ones() == k && *x < 1 << n) {
        return None;
    }
    preserved(&F32.map(u32::from), family)
}

fn verify_cover() {
    let mut reached = [false; 201];
    reached[0] = true;
    for k in 1..=200 {
        reached[k] = [4, 6, 7].into_iter().any(|g| k >= g && reached[k - g]);
    }
    let exceptions: Vec<_> = (3..=200).filter(|k| !reached[*k]).collect();
    assert_eq!(exceptions, [3, 5, 9]);
    let source: Vec<_> = (0..64u32).filter(|x| x.count_ones() == 3).collect();
    let images: Vec<_> = source
        .iter()
        .map(|x| {
            (0..6)
                .filter(|i| x & (1 << i) != 0)
                .fold(0, |mask, i| mask | (0b111 << (3 * i)))
        })
        .collect();
    assert_eq!(source.len(), 20);
    assert!(distinct(&images) && images.iter().all(|x: &u32| x.count_ones() == 9));
    assert_eq!(preserved(&source, &images), Some(480));
}

fn main() {
    assert!(distinct(&F32.map(u32::from)));
    for (table, n, k) in [(MAP6, 12, 6), (MAP7, 14, 7)] {
        let count = embedding(&table.map(u32::from), n, k);
        assert_eq!(count, Some(1211));
        println!(
            "F32 -> V({n},{k}): 32 distinct images, {} triangles preserved",
            count.unwrap()
        );
    }
    verify_cover();
    println!("semigroup <4,6,7> plus direct 3,5 and cloned 9 covers 3 <= k <= 200");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_collisions_and_nonempty_image_triangles() {
        let mut duplicated = MAP6.map(u32::from);
        duplicated[1] = duplicated[0];
        assert_eq!(embedding(&duplicated, 12, 6), None);
        assert_eq!(preserved(&[1, 2, 4], &[3, 5, 9]), None);
    }

    #[test]
    fn manuscript_maps_and_clones_preserve_every_required_triangle() {
        assert_eq!(embedding(&MAP6.map(u32::from), 12, 6), Some(1211));
        assert_eq!(embedding(&MAP7.map(u32::from), 14, 7), Some(1211));
        verify_cover();
    }
}
