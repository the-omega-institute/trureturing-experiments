const W: usize = 11;
type Window = [u8; W];

fn mass(word: &Window) -> usize {
    word.iter().map(|&digit| digit as usize).sum()
}

fn compatible_far(left: &Window, right: &Window) -> bool {
    for start in 0..W {
        let right_shifted: u16 = left[start..]
            .iter()
            .zip(right)
            .map(|(&a, &b)| u16::from(a) * u16::from(b))
            .sum();
        if right_shifted > 4 {
            return false;
        }
        if start != 0 {
            let left_shifted: u16 = right[start..]
                .iter()
                .zip(left)
                .map(|(&a, &b)| u16::from(a) * u16::from(b))
                .sum();
            if left_shifted > 4 {
                return false;
            }
        }
    }
    true
}

fn local(word: &Window) -> bool {
    (7..W).all(|d| {
        word.iter()
            .zip(&word[d..])
            .map(|(&a, &b)| (a + b).saturating_sub(2) as u16)
            .sum::<u16>()
            <= 2
    })
}

fn main() {
    let mut by_mass = vec![Vec::new(); 2 * W + 1];
    for mut index in 0..3_usize.pow(W as u32) {
        let word = std::array::from_fn(|_| {
            let digit = (index % 3) as u8;
            index /= 3;
            digit
        });
        if local(&word) {
            by_mass[mass(&word)].push(word);
        }
    }
    println!(
        "Width-eleven local occupancy counts: {:?}",
        by_mass.iter().map(Vec::len).collect::<Vec<_>>()
    );
    for m in [7, 8, 9] {
        let words = &by_mass[m];
        let mut adj = vec![Vec::new(); words.len()];
        for (i, word) in words.iter().enumerate() {
            let mut support = 0;
            for (j, other) in words.iter().enumerate().skip(i + 1) {
                if compatible_far(word, other) {
                    adj[i].push(j);
                    support += 1;
                }
            }
            assert_eq!(adj[i].len(), support);
        }
        let mut triangles = 0;
        let mut tetrahedra = 0;
        for neighbors in &adj {
            for (offset, &j) in neighbors.iter().enumerate() {
                for (position, &k) in neighbors.iter().enumerate().skip(offset + 1) {
                    if adj[j].binary_search(&k).is_err() {
                        continue;
                    }
                    triangles += 1;
                    for &l in &neighbors[position + 1..] {
                        if adj[j].binary_search(&l).is_ok() && adj[k].binary_search(&l).is_ok() {
                            tetrahedra += 1;
                        }
                    }
                }
            }
        }
        println!(
            "M={m} vertices={} edges={} triangles={triangles} 4-cliques={tetrahedra}",
            words.len(),
            adj.iter().map(Vec::len).sum::<usize>()
        );
    }
}
