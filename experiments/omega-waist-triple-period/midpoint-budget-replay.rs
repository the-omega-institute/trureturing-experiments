use std::collections::{BTreeMap, BTreeSet};

const PERIOD: usize = 2916;
const HALF: usize = PERIOD / 2;
const COMPONENTS: usize = 6;
const PRIME: i64 = 65537;

type Vector = [i64; COMPONENTS];

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct Query {
    a: usize,
    b: usize,
}

impl Query {
    fn window(self) -> [usize; 3] {
        let first = self.a.min(self.b);
        let last = self.a.max(self.b);
        let (_, origin) = [(first, first), (last - first, last), (PERIOD - last, 0)]
            .into_iter()
            .max()
            .unwrap();
        [0, self.a, self.b].map(|t| (PERIOD + t - origin) % PERIOD)
    }

    fn coarse_span(self) -> usize {
        self.window().into_iter().max().unwrap()
    }
}

#[derive(Clone, Copy)]
struct Row {
    values: Vector,
    coefficients: Vector,
}

struct Plan<const FIELD: i64> {
    basis: [Option<Row>; COMPONENTS],
    queries: Vec<(Query, i64)>,
}

impl<const FIELD: i64> Plan<FIELD> {
    fn new() -> Self {
        Self {
            basis: [None; COMPONENTS],
            queries: Vec::new(),
        }
    }

    fn reduce(&self, row: &mut Row) {
        for (j, pivot) in self.basis.iter().enumerate() {
            if let Some(pivot) = pivot {
                let factor = row.values[j];
                for k in 0..COMPONENTS {
                    row.values[k] = (row.values[k] - factor * pivot.values[k]).rem_euclid(FIELD);
                    row.coefficients[k] =
                        (row.coefficients[k] - factor * pivot.coefficients[k]).rem_euclid(FIELD);
                }
            }
        }
    }

    fn add(&mut self, query: Query, offset: i64, values: Vector) {
        if self.queries.len() == COMPONENTS {
            return;
        }
        let mut row = Row {
            values: values.map(|value| value.rem_euclid(FIELD)),
            coefficients: unit(self.queries.len()),
        };
        self.reduce(&mut row);
        if let Some(j) = row.values.iter().position(|&value| value != 0) {
            let mut power = FIELD - 2;
            let mut base = row.values[j];
            let mut inverse = 1;
            while power > 0 {
                if power % 2 != 0 {
                    inverse = inverse * base % FIELD;
                }
                base = base * base % FIELD;
                power /= 2;
            }
            row.values = row.values.map(|value| value * inverse % FIELD);
            row.coefficients = row.coefficients.map(|value| value * inverse % FIELD);
            self.basis[j] = Some(row);
            self.queries.push((query, offset));
        }
    }

    fn weights(&self, index: usize) -> Option<Vector> {
        let mut row = Row {
            values: unit(index),
            coefficients: [0; COMPONENTS],
        };
        self.reduce(&mut row);
        (row.values == [0; COMPONENTS])
            .then(|| row.coefficients.map(|value| (-value).rem_euclid(FIELD)))
    }

    fn solve(&self, index: usize, counts: &[i64]) -> bool {
        let value = self
            .weights(index)
            .unwrap()
            .into_iter()
            .zip(counts)
            .map(|(weight, count)| weight * count)
            .sum::<i64>()
            .rem_euclid(FIELD);
        assert!(matches!(value, 0 | 1));
        value == 1
    }
}

fn unit(index: usize) -> Vector {
    let mut row = [0; COMPONENTS];
    row[index] = 1;
    row
}

struct Support {
    sites: [usize; 10],
    components: Vec<usize>,
    component: [usize; 10],
    opposite: [bool; 10],
}

impl Support {
    fn new(sites: [usize; 10]) -> Self {
        let mut components = Vec::new();
        let mut component = [0; 10];
        let mut opposite = [false; 10];
        for (i, &site) in sites.iter().enumerate() {
            assert!(site < PERIOD);
            assert!(i == 0 || sites[i - 1] < site);
            let residue = site % HALF;
            if let Some(k) = components.iter().position(|&x| x == residue) {
                component[i] = k;
                opposite[i] = true;
            } else {
                component[i] = components.len();
                components.push(residue);
            }
        }
        assert_eq!(components.len(), COMPONENTS + 1);
        Self {
            sites,
            components,
            component,
            opposite,
        }
    }

    fn anchor(&self) -> usize {
        self.sites
            .iter()
            .copied()
            .find(|&site| {
                let residue = site % 243;
                let pair = site / 243 % 6;
                let has = |i| self.components.contains(&(residue + 243 * i));
                let empty_parity = (pair % 2..6).step_by(2).any(|i| !has(i));
                let empty_partner = !has((pair + 3) % 6);
                let singleton = !self.sites.contains(&((site + HALF) % PERIOD));
                (singleton && (empty_parity || empty_partner)) || (empty_parity && empty_partner)
            })
            .expect("a reference crossing")
    }

    fn parity_plan(&self) -> Plan<2> {
        let mut rows = BTreeMap::<Query, (Vector, i64)>::new();
        for (i, &site) in self.sites.iter().enumerate() {
            for (j, &second) in self.sites.iter().enumerate() {
                let a = (PERIOD + second - site) % PERIOD;
                if a == 0 || a >= HALF || self.component[i] == self.component[j] {
                    continue;
                }
                for &last in &self.sites {
                    let b = (PERIOD + last - site) % PERIOD;
                    let (row, constant) = rows.entry(Query { a, b }).or_default();
                    for k in [self.component[i], self.component[j]] {
                        if k != 0 {
                            row[k - 1] ^= 1;
                        }
                    }
                    *constant ^= i64::from(self.opposite[i] != self.opposite[j]);
                }
            }
        }
        let mut rows: Vec<_> = rows.into_iter().collect();
        rows.sort_unstable_by_key(|(query, _)| (query.coarse_span(), *query));
        let mut plan = Plan::new();
        for (query, (values, constant)) in rows {
            plan.add(query, constant, values);
            if plan.queries.len() == COMPONENTS {
                break;
            }
        }
        plan
    }

    fn aggregate_plan(&self, anchor: usize, other: usize) -> (Plan<PRIME>, usize) {
        let a = (PERIOD + other - anchor) % PERIOD;
        let mut columns = Vec::new();
        let mut rows = BTreeMap::<usize, Vector>::new();
        for &start in &self.sites {
            if !self.sites.contains(&((start + a) % PERIOD)) {
                continue;
            }
            let residue = start % HALF;
            let col = if let Some(col) = columns.iter().position(|&x| x == residue) {
                col
            } else {
                columns.push(residue);
                columns.len() - 1
            };
            for &last in &self.sites {
                let b = (PERIOD + last - start) % PERIOD;
                rows.entry(b).or_default()[col] += 1;
            }
        }
        assert!(columns.len() <= COMPONENTS);
        let target = columns.iter().position(|&r| r == anchor % HALF).unwrap();
        let mut rows: Vec<_> = rows.into_iter().collect();
        rows.sort_unstable_by_key(|&(b, _)| (b != 0, Query { a, b }.coarse_span(), b));
        let mut plan = Plan::new();
        for (b, row) in rows {
            plan.add(Query { a, b }, 0, row);
            if plan.weights(target).is_some() {
                break;
            }
        }
        assert_eq!(plan.queries[0].0.b, 0);
        assert!(plan.weights(target).is_some());
        (plan, target)
    }
}

fn count(odd: &[Option<bool>], query: Query) -> i64 {
    let coarse = |i: usize| odd[i % PERIOD];
    let [first, second, last] = query.window();
    let mut total = 0;
    for i in 0..PERIOD {
        if let (Some(left), Some(right), Some(_)) =
            (coarse(i + first), coarse(i + second), coarse(i + last))
        {
            total += i64::from(left != right);
        }
    }
    total
}

fn check_plans(name: &str, support: &Support) {
    let anchor = support.anchor();
    let mut other_components = BTreeSet::from([anchor % HALF]);
    let aggregate: Vec<_> = support
        .sites
        .iter()
        .copied()
        .filter(|&site| other_components.insert(site % HALF))
        .map(|site| (site, support.aggregate_plan(anchor, site)))
        .collect();
    let parity = support.parity_plan();
    assert_eq!(parity.queries.len(), COMPONENTS);
    let unique_count_queries: BTreeSet<_> = aggregate
        .iter()
        .flat_map(|(_, (plan, _))| plan.queries.iter().map(|&(q, _)| q))
        .collect();
    assert!(unique_count_queries.len() <= 36);
    assert!(unique_count_queries.iter().filter(|q| q.b != 0).count() <= 30);

    for mask in 0..(1 << COMPONENTS) {
        let mut odd = vec![None; PERIOD];
        let input: [bool; COMPONENTS + 1] =
            std::array::from_fn(|k| k != 0 && mask & (1 << (k - 1)) != 0);
        for (i, &site) in support.sites.iter().enumerate() {
            odd[site] = Some(input[support.component[i]] ^ support.opposite[i]);
        }
        let counts: Vec<_> = parity
            .queries
            .iter()
            .map(|&(query, offset)| count(&odd, query) - offset)
            .collect();
        for k in 0..COMPONENTS {
            assert_eq!(parity.solve(k, &counts), input[k + 1]);
        }
        for (site, (plan, target)) in &aggregate {
            let counts: Vec<_> = plan.queries.iter().map(|&(q, _)| count(&odd, q)).collect();
            assert_eq!(plan.solve(*target, &counts), odd[*site] != odd[anchor]);
        }
    }
    let span = 2 * parity
        .queries
        .iter()
        .map(|(q, _)| q.coarse_span())
        .max()
        .unwrap();
    println!(
        "{name}: anchor {anchor}, {} aggregate counts, six parity counts at span {span}",
        unique_count_queries.len()
    );
}

fn check_order_18() {
    let mut checked = 0;
    for double_mask in 0_u16..(1 << 9) {
        if double_mask.count_ones() != 3 {
            continue;
        }
        for single_mask in 0_u16..(1 << 9) {
            if single_mask.count_ones() != 4 || double_mask & single_mask != 0 {
                continue;
            }
            for orientation in 0..16 {
                let mut support = Vec::new();
                let mut single = 0;
                for i in 0..9 {
                    if double_mask & (1 << i) != 0 {
                        support.extend([i * 162, HALF + i * 162]);
                    }
                    if single_mask & (1 << i) != 0 {
                        support.push(i * 162 + HALF * ((orientation >> single) & 1));
                        single += 1;
                    }
                }
                support.sort_unstable();
                assert_eq!(
                    Support::new(support.try_into().unwrap())
                        .parity_plan()
                        .queries
                        .len(),
                    COMPONENTS
                );
                checked += 1;
            }
        }
    }
    assert_eq!(checked, 20_160);
    println!("Verified parity rank six on {checked} supports in the order-18 subgroup");
}

fn check_collision_family() {
    let mut checked = 0;
    let mut greatest = 0;
    let mut maximizers = Vec::new();
    for a in 1..=42 {
        for c in 1..=685 {
            let support = Support::new([
                a - 1,
                2 * a + c - 1,
                771,
                1457 - c,
                HALF + a - 1,
                HALF + 2 * a - 1,
                HALF + 2 * a + c - 1,
                2143 + 2 * a,
                PERIOD - 1 - c,
                PERIOD - 1,
            ]);
            let plan = support.parity_plan();
            assert_eq!(plan.queries.len(), COMPONENTS);
            let &(last, _) = plan.queries.last().unwrap();
            let span = 2 * last.coarse_span();
            let x = a + c;
            assert_eq!(span, 2 * x.max(686.min(HALF - 2 * x)));
            if span > greatest {
                maximizers.clear();
                greatest = span;
            }
            if span == greatest {
                maximizers.push((a, c));
            }
            checked += 1;
        }
    }
    assert_eq!(checked, 28_770);
    assert_eq!(greatest, 1454);
    assert_eq!(maximizers, [(42, 685)]);
    println!("Verified the six-count minimum span on all {checked} collision-family supports");
}

fn main() {
    let controls = [
        (
            "one hole",
            [17, 35, 54, 568, 582, 1457, 1475, 1493, 1512, 1530],
        ),
        (
            "two holes",
            [16, 531, 586, 886, 1474, 1492, 1989, 1993, 2344, 2915],
        ),
        (
            "balanced",
            [19, 539, 586, 886, 1477, 1497, 1997, 1998, 2344, 2915],
        ),
        (
            "disconnected pair distances",
            [20, 41, 773, 774, 794, 1457, 1478, 2207, 2231, 2232],
        ),
        (
            "pair-law collision",
            [31, 398, 771, 1122, 1489, 1521, 1856, 2207, 2580, 2915],
        ),
        (
            "972-span witness",
            [31, 517, 771, 1003, 1489, 1521, 1975, 2207, 2461, 2915],
        ),
        (
            "dense",
            [0, 162, 486, 648, 972, 1134, 1296, 1458, 2592, 2754],
        ),
        (
            "isolated double",
            [0, 1, 243, 486, 729, 972, 1215, 1459, 1701, 2430],
        ),
    ];
    assert!((2..=256).all(|divisor| PRIME % divisor != 0));
    for (name, sites) in controls {
        check_plans(name, &Support::new(sites));
    }
    check_order_18();
    check_collision_family();
}
