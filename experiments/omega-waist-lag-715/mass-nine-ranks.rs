//! A rank bound for a mass-nine anchor in the lag-715 folded profile.
use std::collections::BTreeMap;

const REQUIRED_NEAR: usize = 249;
const LONG_BUDGET: usize = 52;
const WEIGHTED_BUDGET: usize = 199;
const ORDINARY: [usize; 3] = [1, 0, 0];
const WEIGHTED: [usize; 3] = [2, 1, 1];

type State = [usize; 6];

struct Edge {
    from: usize,
    to: usize,
    near: usize,
    centers: [usize; 3],
}

struct Exterior {
    indices: BTreeMap<State, usize>,
    edges: Vec<Edge>,
}

impl Exterior {
    fn new() -> Self {
        let mut states = vec![[0; 6]];
        let mut indices = BTreeMap::from([([0; 6], 0)]);
        let mut edges = Vec::new();
        let mut from = 0;
        while from < states.len() {
            let state = states[from];
            for near in 0..=6.min(state[5] + 1) {
                let (next, centers) = advance(state, near);
                let to = *indices.entry(next).or_insert_with(|| {
                    let index = states.len();
                    states.push(next);
                    index
                });
                edges.push(Edge {
                    from,
                    to,
                    near,
                    centers,
                });
            }
            from += 1;
        }
        Self { indices, edges }
    }

    // With the current predecessor state fixed, store the best reward
    // from appending a given number of additional copies.
    fn scores(&self, budget: usize, weights: [usize; 3]) -> Vec<Vec<Vec<usize>>> {
        let mut tables = vec![vec![vec![0; budget + 1]; self.indices.len()]];
        for _ in 0..49 {
            let previous = tables.last().unwrap();
            let mut current = tables[0].clone();
            for edge in &self.edges {
                let cost = weighted(edge.centers, weights);
                for available in cost..=budget {
                    let score = edge.near + previous[edge.to][available - cost];
                    current[edge.from][available] = current[edge.from][available].max(score);
                }
            }
            tables.push(current);
        }
        tables
    }
}

fn advance(mut state: State, near: usize) -> (State, [usize; 3]) {
    let centers = std::array::from_fn(|offset| {
        if offset < near {
            state[6 - near + offset].saturating_sub(offset)
        } else {
            0
        }
    });
    state.rotate_left(1);
    state[5] = near;
    (state, centers)
}

fn weighted(counts: [usize; 3], weights: [usize; 3]) -> usize {
    counts
        .into_iter()
        .zip(weights)
        .map(|(count, weight)| count * weight)
        .sum()
}

fn price(centers: usize, weights: [usize; 3]) -> usize {
    weights[..centers.clamp(1, 3)].iter().sum()
}

fn margin_lists(list: &mut Vec<usize>, by_length: &mut [Vec<Vec<usize>>; 10]) {
    by_length[list.len()].push(list.clone());
    if list.len() == 9 {
        return;
    }
    let limit = (8 - list.len()).min(list.last().copied().unwrap_or(9));
    for near in 0..=limit {
        list.push(near);
        margin_lists(list, by_length);
        list.pop();
    }
}

fn strip_lists(sizes: &mut Vec<usize>, margin: usize, lists: &mut Vec<Vec<usize>>) {
    lists.push(sizes.clone());
    if sizes.len() == 7 {
        return;
    }
    let limit = (8 - sizes.len()).min(sizes.last().copied().unwrap_or(margin));
    for near in 1..=limit {
        sizes.push(near);
        strip_lists(sizes, margin, lists);
        sizes.pop();
    }
}

fn choose_two(n: usize) -> usize {
    n * n.saturating_sub(1) / 2
}

fn block_score(left: &[usize], right: &[usize], weights: [usize; 3]) -> (usize, usize) {
    let mut score = 36 + choose_two(left.len()) + choose_two(right.len());
    let mut cost = 0;
    for &near in left.iter().chain(right) {
        score += near;
        cost += (9 - near) * price(near, weights);
    }
    for &a in left {
        for &b in right {
            if a + b >= 10 {
                cost += price(a + b - 9, weights);
            }
        }
    }
    (score, cost)
}

fn ordinary_strip(bounds: &mut Vec<Option<usize>>, margin: &[usize]) {
    for rank in 1..=7 {
        let mut next = bounds.clone();
        for near in 1..=margin.len().min(9 - rank) {
            let skipped = margin.len() - near;
            let cost = skipped + margin[skipped];
            for available in cost..=LONG_BUDGET {
                if let Some(score) = bounds[available - cost] {
                    next[available] = next[available].max(Some(score + near));
                }
            }
        }
        *bounds = next;
    }
}

fn ordinary_bound(left: &[usize], right: &[usize], exterior: &[usize]) -> Option<usize> {
    let (near, cost) = block_score(left, right, ORDINARY);
    if cost > LONG_BUDGET {
        return None;
    }
    let mut bounds = vec![None; LONG_BUDGET + 1];
    bounds[cost..].fill(Some(near));
    ordinary_strip(&mut bounds, left);
    ordinary_strip(&mut bounds, right);
    bounds
        .iter()
        .zip(exterior.iter().rev())
        .filter_map(|(b, x)| b.map(|v| v + x))
        .max()
}

fn mixed_cost(margin: &[usize], strip: &[usize]) -> usize {
    let mut cost = 0;
    for (i, &near) in strip.iter().enumerate() {
        let skipped = margin.len() - near;
        for addition in 0..skipped {
            let more = strip[..i]
                .iter()
                .filter(|&&size| size >= margin.len() - addition)
                .count();
            cost += price(near + more, WEIGHTED);
        }
        for anchor_copy in 1..=margin[skipped] {
            let centers = margin[skipped..]
                .iter()
                .take_while(|&&count| count >= anchor_copy)
                .count();
            cost += price(centers, WEIGHTED);
        }
    }
    cost
}

fn check_weighted(
    left: &[usize],
    right: &[usize],
    strips: &[Vec<Vec<usize>>; 10],
    exterior: &Exterior,
    scores: &[Vec<Vec<usize>>],
) -> (usize, usize) {
    let (block_near, block_cost) = block_score(left, right, WEIGHTED);
    let exterior_size = 49 - left.len() - right.len();
    let mut bound = 0;
    let mut retained = 0;
    for small in &strips[left.len()] {
        let small_cost = mixed_cost(left, small);
        let small_near = small.iter().sum::<usize>();
        for large in &strips[right.len()] {
            let cost = block_cost + small_cost + mixed_cost(right, large);
            let near = block_near + small_near + large.iter().sum::<usize>();
            let d = large.len();
            let mut state = [0; 6];
            for count in 0..d {
                state = advance(state, count).0;
            }
            for k in 0..=d.min(6) {
                let (next, centers) = advance(state, k);
                let mut total_cost = cost + weighted(centers, WEIGHTED);
                for addition in 1..=right.len() {
                    let count = large[d - k..]
                        .iter()
                        .filter(|&&size| size >= addition)
                        .count();
                    if count > 0 {
                        total_cost += price(count, WEIGHTED);
                    }
                }
                if total_cost > WEIGHTED_BUDGET {
                    continue;
                }
                let remaining = WEIGHTED_BUDGET - total_cost;
                let suffix = scores[exterior_size - d - 1][exterior.indices[&next]][remaining];
                let score = near + choose_two(d) + k + suffix;
                bound = bound.max(score);
                if score >= REQUIRED_NEAR {
                    assert!(left.is_empty());
                    assert_eq!(right, [8, 7, 6, 5, 4, 3, 2, 1]);
                    assert!(small.is_empty());
                    assert_eq!(large.as_slice(), [8]);
                    assert_eq!((k, score), (1, REQUIRED_NEAR));
                    retained += 1;
                }
            }
        }
    }
    (bound, retained)
}

fn main() {
    let mut margins = std::array::from_fn(|_| Vec::new());
    margin_lists(&mut Vec::new(), &mut margins);
    let strips = std::array::from_fn(|margin| {
        let mut lists = Vec::new();
        strip_lists(&mut Vec::new(), margin, &mut lists);
        lists
    });
    let exterior = Exterior::new();
    let ordinary = exterior.scores(LONG_BUDGET, ORDINARY);
    let weighted = exterior.scores(WEIGHTED_BUDGET, WEIGHTED);
    let mut maxima = [None; 19];
    let mut lists = 0;
    let mut weighted_bound = 0;
    let mut retained = 0;
    for (n, maximum) in maxima.iter_mut().enumerate() {
        for first in n.saturating_sub(9)..=n / 2 {
            for left in &margins[first] {
                for right in &margins[n - first] {
                    let bound = ordinary_bound(left, right, &ordinary[48 - n][0]);
                    *maximum = (*maximum).max(bound);
                    if bound.is_some_and(|value| value >= REQUIRED_NEAR) {
                        lists += 1;
                        let (score, count) =
                            check_weighted(left, right, &strips, &exterior, &weighted);
                        weighted_bound = weighted_bound.max(score);
                        retained += count;
                    }
                }
            }
        }
    }
    assert_eq!(
        maxima[..12],
        [231, 237, 239, 246, 248, 250, 249, 252, 249, 243, 236, 216].map(Some)
    );
    assert!(maxima[12..].iter().all(Option::is_none));
    assert_eq!((lists, weighted_bound, retained), (28, REQUIRED_NEAR, 1));
    println!("ordinary maxima={maxima:?}");
    println!("ordinary candidates={lists} weighted maximum={weighted_bound} retained={retained}");
    println!("left=[] right=[8, 7, 6, 5, 4, 3, 2, 1] right strip=[8] first outside k=1");
}
