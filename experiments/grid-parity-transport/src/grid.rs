use crate::random::Random;
use crate::routing::{Counts, check};
use serde::Serialize;

fn vertices(mut mask: u32) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if mask == 0 {
            return None;
        }
        let v = mask.trailing_zeros() as usize;
        mask &= mask - 1;
        Some(v)
    })
}
struct Grid {
    m: usize,
    n: usize,
    adj: Vec<u32>,
    tile: Vec<usize>,
    color: Vec<usize>,
}
#[derive(Serialize)]
pub struct Core {
    r: Vec<i32>,
    edges: Vec<(usize, usize)>,
    t: Vec<i32>,
    h: Vec<i32>,
    s: Vec<i32>,
    d: Option<i32>,
    counts: Counts,
    leaves: Vec<usize>,
}
#[derive(Serialize)]
#[allow(non_snake_case)]
pub struct Witness {
    m: usize,
    n: usize,
    T: Vec<usize>,
    M: Vec<(usize, usize)>,
    core: Core,
}
#[derive(Serialize)]
pub struct Case {
    m: usize,
    n: usize,
    pairs: usize,
}
impl Grid {
    fn new(m: usize, n: usize) -> Self {
        assert!(m % 2 == 0 && n % 2 == 0 && m * n < 32);
        let mut adj = vec![0; m * n];
        for v in 0..m * n {
            let mut edge = |w: usize| {
                adj[v] |= 1 << w;
                adj[w] |= 1 << v;
            };
            if v % n + 1 < n {
                edge(v + 1);
            }
            if v / n + 1 < m {
                edge(v + n);
            }
        }
        let tile = (0..m * n)
            .map(|v| (v / n / 2) * (n / 2) + v % n / 2)
            .collect();
        let color = (0..m * n / 4)
            .map(|i| (i / (n / 2) + i % (n / 2)) % 2)
            .collect();
        Self {
            m,
            n,
            adj,
            tile,
            color,
        }
    }
    fn admissible(&self, chosen: u32, occupied: u32) -> bool {
        vertices(chosen).all(|v| (self.adj[v] & occupied).count_ones() <= 1)
    }

    fn core(&self, chosen: u32, matching: &[(usize, usize)], rng: &mut Random) -> Core {
        let tiles = self.m * self.n / 4;
        let (mut t, mut h, mut s) = (vec![0; tiles], vec![0; tiles], vec![0; tiles]);
        let mut occupied = chosen;
        for v in vertices(chosen) {
            t[self.tile[v]] += 1;
        }
        assert!(t.iter().all(|&n| n <= 2));
        let mut edges = vec![];
        for &(v, w) in matching {
            let bits = (1 << v) | (1 << w);
            assert!(v != w && occupied & bits == 0 && self.adj[v] & (1 << w) != 0);
            occupied |= bits;
            let (a, b) = (self.tile[v], self.tile[w]);
            if a == b {
                h[a] += 1;
            } else if t[a] == 2 {
                assert_ne!(t[b], 2);
                s[b] += 1;
            } else if t[b] == 2 {
                s[a] += 1;
            } else {
                edges.push((a, b));
            }
        }
        assert!(self.admissible(chosen, occupied));
        let r: Vec<_> = (0..tiles).map(|i| 2 - t[i] - h[i] - s[i]).collect();
        let (counts, d, leaves) = check(&edges, &r, &self.color, h.iter().chain(&s).sum(), rng);
        assert_eq!(
            counts.q,
            chosen.count_ones() as i32 + matching.len() as i32 - (self.m * self.n / 2) as i32
        );
        Core {
            r,
            edges,
            t,
            h,
            s,
            d,
            counts,
            leaves,
        }
    }

    fn enumerate(
        &self,
        left: u32,
        chosen: u32,
        occupied: u32,
        matching: &mut Vec<(usize, usize)>,
        rng: &mut Random,
    ) -> usize {
        if left == 0 {
            self.core(chosen, matching, rng);
            return 1;
        }
        let v = left.trailing_zeros() as usize;
        let bit = 1 << v;
        let rest = left ^ bit;
        let mut count = self.enumerate(rest, chosen, occupied, matching, rng);
        if self.admissible(chosen | bit, occupied | bit) {
            count += self.enumerate(rest, chosen | bit, occupied | bit, matching, rng);
        }
        for w in vertices(self.adj[v] & rest) {
            let wb = 1 << w;
            if self.admissible(chosen, occupied | bit | wb) {
                matching.push((v, w));
                count += self.enumerate(rest ^ wb, chosen, occupied | bit | wb, matching, rng);
                matching.pop();
            }
        }
        count
    }
}
pub fn run(m: usize, n: usize, rng: &mut Random) -> Case {
    let grid = Grid::new(m, n);
    let pairs = grid.enumerate((1 << (m * n)) - 1, 0, 0, &mut vec![], rng);
    println!("{m} {n} {pairs}");
    Case { m, n, pairs }
}
pub fn sharp(rng: &mut Random) -> usize {
    let mut visited = 0;
    for d in 2..=60 {
        let mut r = vec![1; d + 1];
        r[0] = 0;
        r[d] = 0;
        let edges: Vec<_> = (0..d).map(|i| (i, i + 1)).collect();
        let colors: Vec<_> = (0..=d).map(|i| i % 2).collect();
        let (c, sep, _) = check(&edges, &r, &colors, 2, rng);
        assert_eq!(sep, Some(d as i32));
        assert_eq!((c.q, c.a, c.b, c.c), (1, 1, 0, 0));
        assert_eq!(r.iter().sum::<i32>() + 2, d as i32 + 1);
        visited += 1;
    }
    visited
}
pub fn witness(rng: &mut Random) -> Witness {
    let grid = Grid::new(4, 6);
    let chosen = [0, 5, 12, 17, 19, 22].into_iter().map(|i| 1 << i).sum();
    let matching = vec![(1, 2), (3, 4), (7, 13), (10, 16), (8, 9)];
    let core = grid.core(chosen, &matching, rng);
    assert_eq!(core.r, [0, 1, 0, 0, 2, 0]);
    assert_eq!(core.edges, [(0, 1), (1, 2)]);
    assert_eq!(
        core.counts,
        Counts {
            a: 1,
            b: 2,
            c: 0,
            o: 0,
            q: -1,
            holes: 4
        }
    );
    Witness {
        m: 4,
        n: 6,
        T: vertices(chosen).collect(),
        M: matching,
        core,
    }
}
