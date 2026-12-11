use crate::random::Random;
use serde::Serialize;
use std::collections::VecDeque;

#[derive(Debug, PartialEq, Serialize)]
pub struct Counts {
    pub a: i32,
    pub b: i32,
    pub c: i32,
    pub o: i32,
    pub q: i32,
    pub holes: i32,
}

#[derive(Default)]
struct Port {
    vertex: usize,
    links: Vec<(usize, i32)>,
    terminal: Option<bool>, // true for a leaf, false for a hole
}
fn connect(ports: &mut [Port], a: usize, b: usize, weight: i32) {
    ports[a].links.push((b, weight));
    ports[b].links.push((a, weight));
}
fn distance(n: usize, edges: &[(usize, usize)], leaves: &[usize]) -> Option<i32> {
    let mut adj = vec![Vec::new(); n];
    for &(a, b) in edges {
        adj[a].push(b);
        adj[b].push(a);
    }
    let mut best = None;
    for &start in leaves {
        let mut dist = vec![-1; n];
        dist[start] = 0;
        let mut queue = VecDeque::from([start]);
        while let Some(a) = queue.pop_front() {
            for &b in &adj[a] {
                if dist[b] >= 0 {
                    continue;
                }
                dist[b] = dist[a] + 1;
                queue.push_back(b);
                if leaves.contains(&b) {
                    best = Some(best.map_or(dist[b], |v: i32| v.min(dist[b])));
                }
            }
        }
    }
    best
}

pub fn check(
    edges: &[(usize, usize)],
    capacity: &[i32],
    color: &[usize],
    extra: i32,
    rng: &mut Random,
) -> (Counts, Option<i32>, Vec<usize>) {
    let mut ports = Vec::new();
    let mut local = vec![Vec::new(); capacity.len()];
    for &(a, b) in edges {
        let i = ports.len();
        for vertex in [a, b] {
            local[vertex].push(ports.len());
            ports.push(Port {
                vertex,
                ..Port::default()
            });
        }
        connect(&mut ports, i, i + 1, 1);
    }
    let mut leaves = Vec::new();
    let mut terminals = Vec::new();
    let mut holes = 0;
    for (v, group) in local.iter_mut().enumerate() {
        assert!((0..=2).contains(&capacity[v]));
        if capacity[v] == 0 {
            assert!(group.len() <= 1);
            if let Some(&i) = group.first() {
                leaves.push(v);
                ports[i].terminal = Some(true);
                terminals.push(i);
            }
            continue;
        }
        let total = 2 * capacity[v] as usize;
        assert!(group.len() <= total);
        while group.len() < total {
            let i = ports.len();
            group.push(i);
            terminals.push(i);
            holes += 1;
            ports.push(Port {
                vertex: v,
                terminal: Some(false),
                ..Port::default()
            });
        }
        // With two or four ports the original recursive pairings are ordered
        // by the first port's partner. The remaining pair is forced.
        let j = 1 + rng.below((group.len() - 1) as u32) as usize;
        connect(&mut ports, group[0], group[j], 0);
        if group.len() == 4 {
            let rest: Vec<_> = (1..4).filter(|&k| k != j).collect();
            connect(&mut ports, group[rest[0]], group[rest[1]], 0);
        }
    }
    assert!(
        ports
            .iter()
            .all(|p| p.links.len() == if p.terminal.is_some() { 1 } else { 2 })
    );
    let demand = capacity.iter().sum::<i32>();
    let mut counts = Counts {
        a: 0,
        b: 0,
        c: 0,
        o: 0,
        q: edges.len() as i32 - demand,
        holes,
    };
    let mut seen = vec![false; ports.len()];
    let mut used = 0;
    for start in terminals {
        if seen[start] {
            continue;
        }
        let (mut prev, mut cur) = (usize::MAX, start);
        let mut length = 0;
        seen[start] = true;
        loop {
            let mut next = ports[cur].links.iter().filter(|(i, _)| *i != prev);
            let &(to, weight) = next.next().unwrap();
            assert!(next.next().is_none() && !seen[to]);
            length += weight;
            prev = cur;
            cur = to;
            seen[cur] = true;
            if ports[cur].terminal.is_some() {
                break;
            }
        }
        assert_eq!(
            length as usize % 2,
            color[ports[cur].vertex] ^ color[ports[start].vertex]
        );
        match (ports[start].terminal.unwrap(), ports[cur].terminal.unwrap()) {
            (true, true) => {
                counts.a += 1;
                counts.o += length % 2;
            }
            (false, false) => counts.b += 1,
            _ => counts.c += 1,
        }
        used += length;
    }
    for start in 0..ports.len() {
        if seen[start] {
            continue;
        }
        let mut stack = vec![start];
        seen[start] = true;
        let mut doubled = 0;
        while let Some(v) = stack.pop() {
            for &(w, weight) in &ports[v].links {
                doubled += weight;
                if !seen[w] {
                    seen[w] = true;
                    stack.push(w);
                }
            }
        }
        assert_eq!(doubled % 4, 0);
        used += doubled / 2;
    }
    assert_eq!(used, edges.len() as i32);
    assert!(crate::policy::balanced(
        used,
        demand,
        leaves.len() as i32,
        holes,
        counts.a,
        counts.b,
        counts.c
    ));
    assert!(extra >= leaves.len() as i32);
    assert!(
        edges
            .iter()
            .all(|(a, b)| !leaves.contains(a) || !leaves.contains(b))
    );
    assert!(demand + extra >= 3 * counts.q + 4 * counts.b + 2 * counts.c + counts.o);
    let separation = distance(capacity.len(), edges, &leaves);
    if let Some(d) = separation {
        assert!(d >= 2 && demand + extra >= (d + 1) * counts.q);
    } else {
        assert!(counts.q <= 0);
    }
    (counts, separation, leaves)
}
