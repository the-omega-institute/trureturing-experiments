use serde::Serialize;
use std::collections::BTreeSet;

#[derive(Serialize)]
pub struct Group {
    permutations: usize,
    image_order: usize,
    kernel_order: usize,
}

pub fn group() -> Group {
    let partners = [[1, 0, 3, 2], [2, 3, 0, 1], [3, 2, 1, 0]];
    let mut image = BTreeSet::new();
    let mut kernel = BTreeSet::new();
    let mut permutations = 0;
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    let p = [a, b, c, d];
                    if p.iter().copied().collect::<BTreeSet<_>>().len() != 4 {
                        continue;
                    }
                    permutations += 1;
                    let action = partners.map(|pair| {
                        let mut moved = [0; 4];
                        for i in 0..4 {
                            moved[p[i]] = p[pair[i]];
                        }
                        partners.iter().position(|v| *v == moved).unwrap()
                    });
                    image.insert(action);
                    if action == [0, 1, 2] {
                        kernel.insert(p);
                    }
                }
            }
        }
    }
    assert_eq!(image.len(), 6);
    assert_eq!(
        kernel,
        BTreeSet::from([[0, 1, 2, 3], partners[0], partners[1], partners[2]])
    );
    Group {
        permutations,
        image_order: image.len(),
        kernel_order: kernel.len(),
    }
}

fn rank(mut a: Vec<Vec<i32>>, prime: i32) -> usize {
    let mut r = 0;
    for j in 0..a[0].len() {
        let Some(i) = (r..a.len()).find(|&i| a[i][j].rem_euclid(prime) != 0) else {
            continue;
        };
        a.swap(r, i);
        let inv = (1..prime)
            .find(|v| (v * a[r][j]).rem_euclid(prime) == 1)
            .unwrap();
        for x in &mut a[r] {
            *x = (*x * inv).rem_euclid(prime);
        }
        let row = a[r].clone();
        for (i, other) in a.iter_mut().enumerate() {
            if i == r {
                continue;
            }
            let k = other[j];
            for (x, y) in other.iter_mut().zip(&row) {
                *x = (*x - k * y).rem_euclid(prime);
            }
        }
        r += 1;
    }
    r
}

pub fn incidence() -> usize {
    let mut graphs = 0;
    for n in 1..=5 {
        let possible: Vec<_> = (0..n)
            .flat_map(|i| (i + 1..n).map(move |j| (i, j)))
            .collect();
        for mask in 0..1usize << possible.len() {
            let edges: Vec<_> = possible
                .iter()
                .enumerate()
                .filter_map(|(j, &e)| (mask & (1 << j) != 0).then_some(e))
                .collect();
            let mut neighbors = vec![Vec::new(); n];
            for &(v, w) in &edges {
                neighbors[v].push(w);
                neighbors[w].push(v);
            }
            let mut colors = vec![None; n];
            let (mut components, mut bipartite) = (0, 0);
            for v in 0..n {
                if colors[v].is_some() {
                    continue;
                }
                components += 1;
                colors[v] = Some(false);
                let mut stack = vec![v];
                let mut good = true;
                while let Some(a) = stack.pop() {
                    for &b in &neighbors[a] {
                        if colors[b].is_none() {
                            colors[b] = Some(!colors[a].unwrap());
                            stack.push(b);
                        } else if colors[a] == colors[b] {
                            good = false;
                        }
                    }
                }
                bipartite += usize::from(good);
            }
            let matrix: Vec<Vec<_>> = (0..n)
                .map(|v| {
                    edges
                        .iter()
                        .map(|&(a, b)| i32::from(a == v || b == v))
                        .collect()
                })
                .collect();
            for p in [2, 3, 5, 7] {
                assert_eq!(
                    rank(matrix.clone(), p),
                    n - if p == 2 { components } else { bipartite }
                );
            }
            graphs += 1;
        }
    }
    let incidence = |a: i32, b: i32, c: i32| [a, a + b, b + c, c];
    let y = incidence(1, -1, 1);
    assert_eq!(y, [1, 0, 0, 1]);
    for a in 0..3 {
        for b in 0..3 {
            for c in 0..3 {
                assert_ne!(incidence(a, b, c), y);
            }
        }
    }
    graphs
}

fn signature(steps: impl Iterator<Item = (i32, i32)>) -> [i32; 5] {
    let (mut x, mut y, mut z, mut h, mut v) = (0, 0, 0, 0, 0);
    for (a, b) in steps {
        z += x * b;
        x += a;
        y += b;
        h += a.abs();
        v += b.abs();
    }
    [x, y, z, h, v]
}

pub fn chronology() -> usize {
    let steps = [(1, 0), (-1, 0), (0, 1), (0, -1)];
    let mut count = 0;
    for n in 0..8 {
        for mask in 0..4usize.pow(n) {
            let word: Vec<_> = (0..n).map(|i| steps[(mask >> (2 * i)) & 3]).collect();
            let [x, y, z, h, v] = signature(word.iter().copied());
            let [xx, yy, zz, hh, vv] = signature(word.iter().rev().map(|&(a, b)| (-a, -b)));
            assert_eq!([xx, yy, zz], [-x, -y, x * y - z]);
            assert_eq!(
                [h % 2, v % 2, hh, vv],
                [x.rem_euclid(2), y.rem_euclid(2), h, v]
            );
            assert_eq!(2 * zz - xx * yy, -(2 * z - x * y));
            count += 1;
        }
    }
    assert_eq!(
        signature([(1, 0), (0, 1), (-1, 0), (0, -1)].into_iter())[..3],
        [0, 0, 1]
    );
    count
}
