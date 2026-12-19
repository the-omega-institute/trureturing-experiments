use crate::algebra::{C, M, Pair, W, act, gcd};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};

const EDGES: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (2, 3), (1, 3), (1, 2)];
type Face = (usize, usize, [usize; 4]);

struct UnionFind(Vec<usize>);
impl UnionFind {
    fn new(n: usize) -> Self {
        Self((0..n).collect())
    }
    fn root(&mut self, mut i: usize) -> usize {
        while self.0[i] != i {
            self.0[i] = self.0[self.0[i]];
            i = self.0[i];
        }
        i
    }
    fn join(&mut self, i: usize, j: usize) {
        let a = self.root(i);
        let b = self.root(j);
        self.0[a] = b;
    }
    fn groups(&mut self) -> Vec<Vec<usize>> {
        let mut parts: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for i in 0..self.0.len() {
            parts.entry(self.root(i)).or_default().push(i);
        }
        parts.into_values().collect()
    }
}
fn edge(a: usize, b: usize) -> usize {
    EDGES
        .iter()
        .position(|&e| e == (a.min(b), a.max(b)))
        .unwrap()
}

fn verify_edge_return(faces: &[Option<Face>], group: &[usize]) {
    let (first_tet, index) = (group[0] / 6, group[0] % 6);
    let (a, b) = EDGES[index];
    let first_in = (0..4).find(|&i| i != a && i != b).unwrap();
    let initial = (first_tet, a, b, first_in);
    let mut state = initial;
    let mut visited = Vec::new();
    for step in 0..group.len() {
        let (t, a, b, incoming) = state;
        visited.push(6 * t + edge(a, b));
        let out = (0..4).find(|&i| i != a && i != b && i != incoming).unwrap();
        let (z, g, p) = faces[4 * t + out].unwrap();
        state = (z, p[a], p[b], g);
        assert!(state != initial || step + 1 == group.len());
    }
    visited.sort_unstable();
    assert_eq!(state, initial);
    assert_eq!(visited, group);
}

fn verify_fan(fans: &[Vec<usize>], group: &[usize]) {
    assert!(group.iter().all(|&i| fans[i].len() == 2));
    let mut reached = BTreeSet::new();
    let mut stack = vec![group[0]];
    while let Some(i) = stack.pop() {
        if reached.insert(i) {
            stack.extend(&fans[i]);
        }
    }
    assert_eq!(reached, group.iter().copied().collect());
}

fn topology(n: usize, shift: Pair) -> Value {
    let mut faces = vec![None; 4 * n];
    let mut edges = UnionFind::new(6 * n);
    let mut vertices = UnionFind::new(4 * n);
    let mut dual = UnionFind::new(n);
    let mut ends = UnionFind::new(12 * n);
    let mut fans = vec![vec![]; 12 * n];
    for (f, g, p, advance) in [(0, 3, [3, 0, 1, 2], shift.0), (1, 2, [3, 2, 0, 1], shift.1)] {
        assert_eq!(p[f], g);
        let mut sorted = p;
        sorted.sort_unstable();
        assert_eq!(sorted, [0, 1, 2, 3]);
        let inversions: usize = (0..4)
            .map(|i| (i + 1..4).filter(|&j| p[i] > p[j]).count())
            .sum();
        assert_eq!(inversions % 2, 1);
        let inverse = std::array::from_fn(|i| p.iter().position(|&j| j == i).unwrap());
        for t in 0..n {
            let z = (t + advance as usize) % n;
            assert!(faces[4 * t + f].replace((z, g, p)).is_none());
            assert!(faces[4 * z + g].replace((t, f, inverse)).is_none());
            dual.join(t, z);
            for (a, &pa) in p.iter().enumerate() {
                if a != f {
                    vertices.join(4 * t + a, 4 * z + pa);
                }
            }
            for (j, &(a, b)) in EDGES.iter().enumerate() {
                if f == a || f == b {
                    continue;
                }
                let x = 6 * t + j;
                let y = 6 * z + edge(p[a], p[b]);
                edges.join(x, y);
                for end in 0..2 {
                    let xx = 2 * x + end;
                    let yy = 2 * y + (end ^ usize::from(p[a] > p[b]));
                    ends.join(xx, yy);
                    fans[xx].push(yy);
                    fans[yy].push(xx);
                }
            }
        }
    }
    assert!(faces.iter().all(Option::is_some));
    assert_eq!(dual.groups().len(), 1);
    assert_eq!(vertices.groups().len(), 1);
    let classes = edges.groups();
    let mut degrees: Vec<_> = classes.iter().map(Vec::len).collect();
    degrees.sort_unstable();
    assert_eq!(degrees, [3 * n, 3 * n]);
    let links = ends.groups();
    assert_eq!(links.len(), 4);
    for j in 0..6 * n {
        assert_ne!(ends.root(2 * j), ends.root(2 * j + 1));
    }
    for class in &classes {
        verify_edge_return(&faces, class);
    }
    for link in &links {
        verify_fan(&fans, link);
    }
    let genus = n - 1;
    assert_eq!(4 - 6 * n as i64 + 4 * n as i64, 2 - 2 * genus as i64);
    json!({"tetrahedra":n,"edge_degrees":degrees,"link":[links.len(),6*n,4*n],"genus":genus})
}

pub fn check() -> Value {
    let mut families = Vec::new();
    let (mut packets, mut evolutions) = (0, 0);
    for n in [5i64, 25, 125] {
        let mut observation = (n - 1, 2);
        let mut states: Vec<Pair> = (0..5)
            .map(|j| (j * (n / 5), (1 + 2 * j * (n / 5)) % n))
            .collect();
        for (which, &state) in states.iter().enumerate() {
            assert_eq!(act(C, state, n), observation);
            let data = topology(n as usize, state);
            if which == 0 {
                families.push(data);
            }
            packets += 1;
        }
        for _ in 0..16 {
            assert_eq!(states.iter().copied().collect::<BTreeSet<_>>().len(), 5);
            assert!(states.iter().all(|&z| act(C, z, n) == observation));
            assert!(gcd(observation.0, n) == 1 && gcd(observation.1, n) == 1);
            states = states.into_iter().map(|z| act(W, z, n)).collect();
            observation = act(M, observation, n);
            evolutions += 5;
        }
        let cosine = (2.0 * std::f64::consts::PI / (3 * n) as f64).cos();
        let x = cosine / (2.0 * cosine - 1.0);
        assert!(x > 1.0 && (x / (2.0 * x - 1.0) - cosine).abs() < 1e-14);
    }
    json!({"families":families,"actual_packet_checks":packets,"fibonacci_phase_evolution_checks":evolutions,
           "distinctness":"marked covers over the fixed framed base only"})
}
