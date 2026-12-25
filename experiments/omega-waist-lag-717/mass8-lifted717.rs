const WIDTH: usize = 12;
const MARGIN: usize = WIDTH - 1;
const WEIGHT: u32 = 58;
const REQUIRED: u32 = 540;

#[derive(Clone, Copy, Debug)]
struct Word {
    positive: u64,
    double: u64,
}

impl Word {
    fn from_ternary(mut value: u32, width: usize) -> Self {
        let mut word = Self {
            positive: 0,
            double: 0,
        };
        for position in 0..width {
            let digit = value % 3;
            if digit > 0 {
                word.positive |= 1 << position;
            }
            if digit == 2 {
                word.double |= 1 << position;
            }
            value /= 3;
        }
        word
    }

    fn mass(self) -> u32 {
        self.positive.count_ones() + self.double.count_ones()
    }

    fn shifted(self, offset: usize) -> Self {
        Self {
            positive: self.positive << offset,
            double: self.double << offset,
        }
    }

    fn shr(self, offset: usize) -> Self {
        Self {
            positive: self.positive >> offset,
            double: self.double >> offset,
        }
    }

    fn prefix(self, width: usize) -> Self {
        let mask = (1 << width) - 1;
        Self {
            positive: self.positive & mask,
            double: self.double & mask,
        }
    }

    fn reverse(self, width: usize) -> Self {
        Self {
            positive: self.positive.reverse_bits() >> (64 - width),
            double: self.double.reverse_bits() >> (64 - width),
        }
    }

    fn join(self, other: Self) -> Self {
        debug_assert_eq!(self.positive & other.positive, 0);
        Self {
            positive: self.positive | other.positive,
            double: self.double | other.double,
        }
    }

    fn product(self, other: Self) -> u32 {
        (self.positive & other.positive).count_ones()
            + (self.double & other.positive).count_ones()
            + (self.positive & other.double).count_ones()
            + (self.double & other.double).count_ones()
    }

    fn overlap_lower(self, other: Self) -> u32 {
        (self.double & other.positive).count_ones() + (self.positive & other.double).count_ones()
    }
}

fn binary_overlap(lag: usize) -> u32 {
    30 - 4 * lag.min(7) as u32
}

fn valid(word: Word, length: usize, cap: u32) -> bool {
    for lag in WIDTH..length {
        if word.product(word.shr(lag)) > 4 {
            return false;
        }
    }
    for lag in 1..WIDTH {
        if word.overlap_lower(word.shr(lag)) > binary_overlap(lag) {
            return false;
        }
    }
    (0..=length - WIDTH).all(|start| word.shr(start).prefix(WIDTH).mass() <= cap)
}

fn caps(anchor: Word, words: &[(Word, u32)], bound: u32) -> [u32; WIDTH] {
    let mut caps = [0; WIDTH];
    for &(word, mass) in words {
        if mass > bound {
            continue;
        }
        let mut latest = 2 * WIDTH - 1;
        for offset in -(MARGIN as isize)..=MARGIN as isize {
            let (a, b) = if offset < 0 {
                (anchor, word.shifted((-offset) as usize))
            } else {
                (anchor.shifted(offset as usize), word)
            };
            if a.product(b) > 4 {
                latest = latest.min((MARGIN as isize - offset) as usize);
            }
            let lower = a.overlap_lower(b);
            if lower > 2 {
                latest = latest.min((((30 - lower) / 4) as isize - offset).max(0) as usize);
            }
            if latest < WIDTH {
                break;
            }
        }
        for start in WIDTH..=latest {
            caps[start - WIDTH] = caps[start - WIDTH].max(mass);
        }
    }
    caps
}

fn excess(caps: &[u32; WIDTH]) -> u32 {
    let global = caps[WIDTH - 1];
    let mut mass_left = caps[WIDTH - 2];
    let mut total = 0;
    for &cap in &caps[..MARGIN] {
        let assigned = mass_left.min(2);
        total += (cap - global) * assigned;
        mass_left -= assigned;
    }
    total
}

#[derive(Clone, Copy)]
struct Margin {
    word: Word,
    mixed: u32,
    excess: u32,
}

fn margins(anchor: Word, strips: &[Word], caps: &[u32; WIDTH], bound: u32) -> Vec<Margin> {
    let far = excess(caps);
    let joined_anchor = anchor.shifted(MARGIN);
    let mut result = Vec::new();
    for &word in strips {
        let mass = word.mass();
        if mass > caps[0] || !valid(joined_anchor.join(word), WIDTH + MARGIN, bound) {
            continue;
        }
        let mixed = (1..WIDTH)
            .map(|lag| word.product(joined_anchor.shr(lag)))
            .sum();
        let excess = (caps[0] - caps[WIDTH - 1]) * mass + far;
        result.push(Margin {
            word,
            mixed,
            excess,
        });
    }
    result
}

// The possible centers of a distant exterior pair lie in a ten-site
// window with each of its endpoints. An improvement over the far cap
// can only arise when both endpoint windows begin near the same margin.
fn far_compatible(first: Word, second: Word) -> bool {
    (0..WIDTH)
        .all(|d| first.product(second.shifted(d)) <= 4 && second.product(first.shifted(d)) <= 4)
}

fn far_window_mass(
    anchor: Word,
    words: &[(Word, u32)],
    global: u32,
    exterior_cap: u32,
) -> Option<u32> {
    if global < 5 {
        return None;
    }
    let compatible: Vec<_> = words
        .iter()
        .filter_map(|&(word, mass)| {
            (mass == global && far_compatible(anchor, word)).then_some(word)
        })
        .collect();
    assert!(!compatible.is_empty());
    if compatible.iter().enumerate().any(|(i, &word)| {
        compatible[i + 1..]
            .iter()
            .any(|&other| far_compatible(word, other))
    }) {
        return None;
    }
    // The starts of distant maximum-mass windows differ by at most 22.
    // Their union lies in 34 sites and has at most 4(34-12) distant
    // pairs of copies, so the rank-separation bound gives cap + 12.
    Some(exterior_cap + 12)
}

fn digit(word: Word, index: usize) -> i32 {
    word.shr(index).prefix(1).mass() as i32
}

fn exact_side_options(
    anchor: Word,
    margin: &Margin,
    caps: &[u32; WIDTH],
    rank_baseline: u32,
    center_caps: &[u32; MARGIN],
    bound: u32,
) -> Vec<(i32, Word)> {
    let start = anchor.join(margin.word.reverse(MARGIN).shifted(WIDTH));
    let mut candidates = vec![start];
    for i in 0..MARGIN {
        let position = 2 * WIDTH - 1 + i;
        let mut next = Vec::new();
        for prefix in candidates {
            for value in 0..=2 {
                let extension = prefix.join(Word::from_ternary(value, 1).shifted(position));
                if valid(extension, position + 1, bound) {
                    next.push(extension);
                }
            }
        }
        candidates = next;
    }

    let mut possibilities = Vec::new();
    for extended in candidates {
        let mut prefix = [0; 3 * WIDTH - 1];
        for i in 0..3 * WIDTH - 2 {
            prefix[i + 1] = prefix[i] + digit(extended, i);
        }
        let window_masses: [i32; MARGIN] =
            std::array::from_fn(|i| prefix[2 * WIDTH + i] - prefix[WIDTH + i]);
        if window_masses
            .iter()
            .enumerate()
            .any(|(i, &mass)| mass > caps[i] as i32)
        {
            continue;
        }
        let mut excess = 0;
        for x in WIDTH..3 * WIDTH - 2 {
            let first_start = (x + 1).saturating_sub(WIDTH).max(WIDTH);
            let last_start = x.min(2 * WIDTH - 2);
            let mut cap = rank_baseline as i32;
            for s in first_start..=last_start {
                cap = cap.max(window_masses[s - WIDTH]);
            }
            excess += 2 * digit(extended, x) * (cap - rank_baseline as i32);
        }
        for y in 2 * WIDTH - 1..3 * WIDTH - 2 {
            let value = digit(extended, y);
            if value == 0 {
                continue;
            }
            for (i, &baseline) in center_caps.iter().enumerate() {
                let distance = WIDTH + i;
                let x = y - distance;
                let product = value * digit(extended, x);
                let center_delta = if x < WIDTH {
                    -(baseline as i32)
                } else {
                    prefix[x + WIDTH] - prefix[y + 1 - WIDTH] - baseline as i32
                };
                excess += product * center_delta;
            }
        }
        possibilities.push((excess, extended));
    }
    possibilities
}

fn compatible_cluster(anchor: Word, cluster: Word, length: usize) -> bool {
    (0..length).all(|i| anchor.shifted(i).product(cluster) <= 4)
        && (1..WIDTH).all(|i| anchor.product(cluster.shifted(i)) <= 4)
}

fn exact_far_mass(anchor: Word, words: &[(Word, u32)], global: u32) -> u32 {
    let far_words: Vec<_> = words
        .iter()
        .filter_map(|&(word, mass)| {
            (mass == global && far_compatible(anchor, word)).then_some(word)
        })
        .collect();
    let mut best = 2 * global;
    for distance in WIDTH..2 * WIDTH - 1 {
        let gap_len = distance - WIDTH;
        if 2 * global + 2 * gap_len as u32 <= best {
            continue;
        }
        for &first in &far_words {
            'pair: for &last in &far_words {
                let endpoints = first.join(last.shifted(distance));
                if !valid(endpoints, distance + WIDTH, global)
                    || !compatible_cluster(anchor, endpoints, distance + WIDTH)
                {
                    continue 'pair;
                }
                for value in 1..3_u32.pow(gap_len as u32) {
                    let gap = Word::from_ternary(value, gap_len);
                    let mass = 2 * global + gap.mass();
                    if mass <= best {
                        continue;
                    }
                    let block = endpoints.join(gap.shifted(WIDTH));
                    if valid(block, distance + WIDTH, global)
                        && compatible_cluster(anchor, block, distance + WIDTH)
                    {
                        best = mass;
                    }
                }
            }
        }
    }
    best
}

fn local_lift_exists(word: Word, length: usize) -> bool {
    let sites: Vec<_> = (0..length).filter(|&i| digit(word, i) == 1).collect();
    let mut same = vec![0; length];
    let mut different = vec![0; length];
    for d in 1..length {
        let lower = word.overlap_lower(word.shr(d));
        same[d] = lower;
        different[d] = lower;
    }

    fn choose(
        sites: &[usize],
        bits: &mut [bool],
        position: usize,
        same: &mut [u32],
        different: &mut [u32],
    ) -> bool {
        if position == sites.len() {
            return true;
        }
        let x = sites[position];
        let values = if position == 0 {
            &[false][..]
        } else {
            &[false, true][..]
        };
        for &value in values {
            let mut valid = true;
            bits[position] = value;
            for prior in 0..position {
                let d = x - sites[prior];
                if value == bits[prior] {
                    same[d] += 1;
                    valid &= same[d] <= binary_overlap(d);
                } else {
                    different[d] += 1;
                    valid &= d < WIDTH || different[d] <= 2;
                }
            }
            if valid && choose(sites, bits, position + 1, same, different) {
                return true;
            }
            for prior in 0..position {
                let d = x - sites[prior];
                if value == bits[prior] {
                    same[d] -= 1;
                } else {
                    different[d] -= 1;
                }
            }
        }
        false
    }
    choose(
        &sites,
        &mut vec![false; sites.len()],
        0,
        &mut same,
        &mut different,
    )
}

fn full_far_cap(joined: Word, length: usize, words_by_mass: &[Vec<Word>], anchor_cap: u32) -> u32 {
    (1..=anchor_cap)
        .rev()
        .find(|&mass| {
            words_by_mass[mass as usize]
                .iter()
                .any(|&word| compatible_cluster(word, joined, length))
        })
        .unwrap_or(0)
}

const FULL_LENGTH: usize = WIDTH;
const END_LENGTH: usize = 2 * MARGIN;
const JOIN_LENGTH: usize = FULL_LENGTH + END_LENGTH;

fn full_near_total(word: Word, length: usize) -> i32 {
    word.product(word.prefix(length)) as i32
        + 2 * (1..WIDTH)
            .map(|d| word.product(word.shr(d)) as i32)
            .sum::<i32>()
}

struct EndSearch {
    site: [i32; JOIN_LENGTH],
    long: [i32; JOIN_LENGTH],
    short: [i32; WIDTH],
    singleton_caps: [i32; END_LENGTH],
    full_width_cap: i32,
    external_cap: i32,
    base: i32,
    center: [i32; MARGIN],
    budget: i32,
    occupied: Vec<usize>,
    mixed_coefficient: [i32; END_LENGTH],
    cross_penalty: [i32; END_LENGTH],
    best: [i32; 4],
    count: usize,
}

impl EndSearch {
    fn new(
        word: Word,
        full_width_cap: i32,
        external_cap: i32,
        base: i32,
        far: i32,
        budget: i32,
    ) -> Self {
        let mut side = Self {
            site: [0; JOIN_LENGTH],
            long: [0; JOIN_LENGTH],
            short: [0; WIDTH],
            singleton_caps: [2; END_LENGTH],
            full_width_cap,
            external_cap,
            base,
            center: std::array::from_fn(|i| (far - 1).min((2 * (MARGIN - i)) as i32)),
            budget,
            occupied: Vec::with_capacity(JOIN_LENGTH),
            mixed_coefficient: [0; END_LENGTH],
            cross_penalty: [0; END_LENGTH],
            best: [i32::MIN / 4; 4],
            count: 0,
        };
        for i in 0..FULL_LENGTH {
            side.site[i] = digit(word, i);
            if side.site[i] > 0 {
                side.occupied.push(i);
            }
        }
        for d in 1..WIDTH {
            side.short[d] = word.overlap_lower(word.shr(d)) as i32;
        }
        for d in WIDTH..FULL_LENGTH {
            side.long[d] = word.product(word.shr(d)) as i32;
        }
        for i in FULL_LENGTH..JOIN_LENGTH {
            side.mixed_coefficient[i - FULL_LENGTH] = (1..WIDTH)
                .filter_map(|d| (i - d < FULL_LENGTH).then_some(side.site[i - d]))
                .sum();
            side.cross_penalty[i - FULL_LENGTH] = (WIDTH..=2 * MARGIN)
                .filter_map(|d| {
                    (i - d < FULL_LENGTH).then_some(side.site[i - d] * side.center[d - WIDTH])
                })
                .sum();
            for v in (1..=2).rev() {
                if (0..FULL_LENGTH).all(|j| {
                    let lag = i - j;
                    if lag < WIDTH {
                        side.short[lag] + (v + side.site[j] - 2).max(0)
                            <= binary_overlap(lag) as i32
                    } else {
                        side.long[lag] + v * side.site[j] <= 4
                    }
                }) {
                    side.singleton_caps[i - FULL_LENGTH] = v;
                    break;
                }
                side.singleton_caps[i - FULL_LENGTH] = 0;
            }
        }
        side
    }

    fn score(&self) -> [i32; 4] {
        let mut prefix = [0; END_LENGTH + 1];
        let site = &self.site[FULL_LENGTH..];
        for i in 0..END_LENGTH {
            prefix[i + 1] = prefix[i] + site[i];
        }
        let cap: [i32; MARGIN] = std::array::from_fn(|i| prefix[i + WIDTH] - prefix[i]);
        let mut rank = 0;
        let mut exact_mass = 0;
        let mut mixed = 0;
        let mut correction = 0;
        for y in 0..END_LENGTH {
            let v = site[y];
            if v == 0 {
                continue;
            }
            if y < MARGIN {
                rank += v * (prefix[y + WIDTH] - self.base);
                exact_mass += v;
            } else {
                let first = y - MARGIN;
                let bound = cap[first..]
                    .iter()
                    .copied()
                    .max()
                    .unwrap_or(self.base)
                    .max(self.base);
                rank += v * (bound - self.base);
            }
            mixed += v * self.mixed_coefficient[y];
            correction -= v * self.cross_penalty[y];
            if y >= WIDTH {
                for x in 0..=y - WIDTH {
                    if site[x] == 0 {
                        continue;
                    }
                    let first = (y - MARGIN).max(MARGIN);
                    let actual = if x + WIDTH > first {
                        prefix[x + WIDTH] - prefix[first]
                    } else {
                        0
                    };
                    correction += v * site[x] * (actual - self.center[y - x - WIDTH]);
                }
            }
        }
        std::array::from_fn(|i| {
            let slope = (i + 1) as i32;
            slope * (rank + 2 * mixed) + correction - slope * (slope - 1) / 2 * exact_mass
        })
    }

    fn visit(&mut self, i: usize, mass: i32) {
        if i == JOIN_LENGTH {
            self.count += 1;
            let scores = self.score();
            for (best, score) in self.best.iter_mut().zip(scores) {
                *best = (*best).max(score);
            }
            return;
        }
        let first = i + 1 - WIDTH;
        let running: i32 = self.site[first..i].iter().sum();
        let window_cap = if first >= FULL_LENGTH {
            self.external_cap
        } else {
            self.full_width_cap
        };
        let cap = self.singleton_caps[i - FULL_LENGTH]
            .min(window_cap - running)
            .min(self.budget - mass);
        if cap < 0 {
            return;
        }
        self.site[i] = 0;
        self.visit(i + 1, mass);
        for v in 1..=cap {
            let allowed = self.occupied.iter().all(|&j| {
                let lag = i - j;
                if lag < WIDTH {
                    self.short[lag] + (v + self.site[j] - 2).max(0) <= binary_overlap(lag) as i32
                } else {
                    self.long[lag] + v * self.site[j] <= 4
                }
            });
            if !allowed {
                continue;
            }
            for &j in &self.occupied {
                let lag = i - j;
                if lag < WIDTH {
                    self.short[lag] += (v + self.site[j] - 2).max(0);
                } else {
                    self.long[lag] += v * self.site[j];
                }
            }
            self.site[i] = v;
            self.occupied.push(i);
            self.visit(i + 1, mass + v);
            assert_eq!(self.occupied.pop(), Some(i));
            for &j in &self.occupied {
                let lag = i - j;
                if lag < WIDTH {
                    self.short[lag] -= (v + self.site[j] - 2).max(0);
                } else {
                    self.long[lag] -= v * self.site[j];
                }
            }
        }
        self.site[i] = 0;
    }
}

struct TwoBlockEnd {
    length: usize,
    other: Vec<i32>,
    cross: [i32; JOIN_LENGTH + FULL_LENGTH],
    site: [i32; JOIN_LENGTH],
    long: [i32; JOIN_LENGTH],
    short: [i32; WIDTH],
    singleton_caps: [i32; END_LENGTH],
    full_width_cap: i32,
    external_cap: i32,
    base: i32,
    center: [i32; MARGIN],
    budget: i32,
    best: [i32; 4],
    count: usize,
}

impl TwoBlockEnd {
    fn new(
        word: Word,
        length: usize,
        other_word: Word,
        other_length: usize,
        full_width_cap: i32,
        external_cap: i32,
        base: i32,
        far: i32,
        budget: i32,
    ) -> Self {
        let mut side = Self {
            length,
            other: (0..other_length).map(|j| digit(other_word, j)).collect(),
            cross: [0; JOIN_LENGTH + FULL_LENGTH],
            site: [0; JOIN_LENGTH],
            long: [0; JOIN_LENGTH],
            short: [0; WIDTH],
            singleton_caps: [2; END_LENGTH],
            full_width_cap,
            external_cap,
            base,
            center: std::array::from_fn(|i| (far - 1).min((2 * (MARGIN - i)) as i32)),
            budget,
            best: [i32::MIN / 4; 4],
            count: 0,
        };
        for i in 0..length {
            side.site[i] = digit(word, i);
        }
        for i in 0..length {
            for (j, &v) in side.other.iter().enumerate() {
                side.cross[i + FULL_LENGTH - j] += v * side.site[i];
            }
        }
        for d in 1..WIDTH {
            side.short[d] = word.overlap_lower(word.shr(d)) as i32;
        }
        for d in WIDTH..length {
            side.long[d] = word.product(word.shr(d)) as i32;
        }
        for i in length..length + END_LENGTH {
            for v in (1..=2).rev() {
                if side
                    .other
                    .iter()
                    .enumerate()
                    .all(|(j, &w)| side.cross[i + FULL_LENGTH - j] + v * w <= 4)
                    && (0..length).all(|j| {
                        let lag = i - j;
                        if lag < WIDTH {
                            side.short[lag] + (v + side.site[j] - 2).max(0)
                                <= binary_overlap(lag) as i32
                        } else {
                            side.long[lag] + v * side.site[j] <= 4
                        }
                    })
                {
                    side.singleton_caps[i - length] = v;
                    break;
                }
                side.singleton_caps[i - length] = 0;
            }
        }
        side
    }

    fn score(&self) -> [i32; 4] {
        let mut prefix = [0; JOIN_LENGTH + 1];
        for j in 0..self.length + END_LENGTH {
            prefix[j + 1] = prefix[j] + self.site[j];
        }

        let mut rank = 0;
        let mut exact_mass = 0;
        let mut mixed = 0;
        let mut correction = 0;
        for y in self.length..self.length + END_LENGTH {
            let v = self.site[y];
            if v == 0 {
                continue;
            }
            let earliest = self.length.max(y.saturating_sub(MARGIN));
            let latest = y.min(self.length + MARGIN - 1);
            let near_cap = (earliest..=latest)
                .map(|s| prefix[s + WIDTH] - prefix[s])
                .max()
                .unwrap_or(self.base)
                .max(self.base);
            if y < self.length + MARGIN {
                let neighborhood = prefix[y + WIDTH] - prefix[self.length];
                rank += v * (neighborhood - self.base);
                exact_mass += v;
            } else {
                rank += v * (near_cap - self.base);
            }
            for d in 1..WIDTH {
                let Some(x) = y.checked_sub(d) else {
                    continue;
                };
                if x < self.length {
                    mixed += v * self.site[x];
                }
            }
            for d in WIDTH..=2 * MARGIN {
                let Some(x) = y.checked_sub(d) else {
                    continue;
                };
                let baseline = self.center[d - WIDTH];
                let actual = if x < self.length {
                    0
                } else {
                    let first = (y - MARGIN).max(self.length + MARGIN);
                    if x + WIDTH > first {
                        prefix[x + WIDTH] - prefix[first]
                    } else {
                        0
                    }
                };
                correction += v * self.site[x] * (actual - baseline);
            }
        }
        std::array::from_fn(|i| {
            let slope = (i + 1) as i32;
            let intercept = slope * (slope - 1) / 2;
            slope * (rank + 2 * mixed) + correction - intercept * exact_mass
        })
    }

    fn visit(&mut self, i: usize, mass: i32) {
        if i == self.length + END_LENGTH {
            self.count += 1;
            let scores = self.score();
            for (best, score) in self.best.iter_mut().zip(scores) {
                *best = (*best).max(score);
            }
            return;
        }
        let first = i + 1 - WIDTH;
        let running: i32 = self.site[first..i].iter().sum();
        let window_cap = if first >= self.length {
            self.external_cap
        } else {
            self.full_width_cap
        };
        let cap = self.singleton_caps[i - self.length]
            .min(window_cap - running)
            .min(self.budget - mass);
        for v in 0..=cap {
            let allowed = self
                .other
                .iter()
                .enumerate()
                .all(|(j, &w)| self.cross[i + FULL_LENGTH - j] + v * w <= 4)
                && (0..i).all(|j| {
                    let lag = i - j;
                    if lag < WIDTH {
                        self.short[lag] + (v + self.site[j] - 2).max(0)
                            <= binary_overlap(lag) as i32
                    } else {
                        self.long[lag] + v * self.site[j] <= 4
                    }
                });
            if !allowed {
                continue;
            }
            if v > 0 {
                for (j, &w) in self.other.iter().enumerate() {
                    self.cross[i + FULL_LENGTH - j] += v * w;
                }
                for j in 0..i {
                    let lag = i - j;
                    if lag < WIDTH {
                        self.short[lag] += (v + self.site[j] - 2).max(0);
                    } else {
                        self.long[lag] += v * self.site[j];
                    }
                }
            }
            self.site[i] = v;
            self.visit(i + 1, mass + v);
            if v > 0 {
                for (j, &w) in self.other.iter().enumerate() {
                    self.cross[i + FULL_LENGTH - j] -= v * w;
                }
                for j in 0..i {
                    let lag = i - j;
                    if lag < WIDTH {
                        self.short[lag] -= (v + self.site[j] - 2).max(0);
                    } else {
                        self.long[lag] -= v * self.site[j];
                    }
                }
            }
        }
        self.site[i] = 0;
    }
}

fn split_rank_bound(
    block: Word,
    m: u32,
    global: u32,
    far: u32,
    covered: Option<u32>,
) -> (i32, usize, usize) {
    assert!(far >= 1);
    let budget = (WEIGHT - block.mass()) as i32;
    let (base, covered) = covered.map_or((far as i32, 0), |mass| (far as i32 - 1, mass as i32));
    let mut right = EndSearch::new(block, m as i32, global as i32, base, far as i32, budget);
    let mut left = EndSearch::new(
        block.reverse(FULL_LENGTH),
        m as i32,
        global as i32,
        base,
        far as i32,
        budget,
    );
    let base_error: i32 = (WIDTH..=2 * MARGIN)
        .map(|d| (4 - right.long[d]) * right.center[d - WIDTH])
        .sum();
    right.visit(FULL_LENGTH, 0);
    left.visit(FULL_LENGTH, 0);
    let fixed = full_near_total(block, FULL_LENGTH) + budget * base + covered;
    let bound = (1..=4)
        .map(|slope| {
            let offset = slope * (slope - 1) / 2;
            (slope * fixed
                + offset * budget
                + base_error
                + left.best[slope as usize - 1]
                + right.best[slope as usize - 1])
                .div_euclid(slope)
        })
        .min()
        .unwrap();
    (bound, left.count, right.count)
}

fn contained_high_window_mass(block: Word, far: u32, words_by_mass: &[Vec<Word>]) -> Option<u32> {
    if far < 5 {
        return None;
    }
    let compatible: Vec<_> = words_by_mass[far as usize]
        .iter()
        .copied()
        .filter(|&word| compatible_cluster(word, block, FULL_LENGTH))
        .collect();
    if compatible.iter().enumerate().any(|(i, &word)| {
        compatible[i + 1..]
            .iter()
            .any(|&other| far_compatible(word, other))
    }) {
        None
    } else {
        Some(far + 12)
    }
}

fn middle_two_block_bound(block: Word, second: Word, third_cap: u32) -> (i32, usize) {
    let budget = (WEIGHT - block.mass() - second.mass()) as i32;
    let cap = third_cap as i32;
    let mut ends = [
        TwoBlockEnd::new(block, FULL_LENGTH, second, WIDTH, 8, 8, cap, cap, budget),
        TwoBlockEnd::new(
            block.reverse(FULL_LENGTH),
            FULL_LENGTH,
            second.reverse(WIDTH),
            WIDTH,
            8,
            8,
            cap,
            cap,
            budget,
        ),
        TwoBlockEnd::new(second, WIDTH, block, FULL_LENGTH, 8, 8, cap, cap, budget),
        TwoBlockEnd::new(
            second.reverse(WIDTH),
            WIDTH,
            block.reverse(FULL_LENGTH),
            FULL_LENGTH,
            8,
            8,
            cap,
            cap,
            budget,
        ),
    ];
    let error: i32 = (WIDTH..=2 * MARGIN)
        .map(|d| (4 - ends[0].long[d]) * ends[0].center[d - WIDTH])
        .sum();
    for (i, end) in ends.iter_mut().enumerate() {
        end.visit(if i < 2 { FULL_LENGTH } else { WIDTH }, 0);
    }
    let core = full_near_total(block, FULL_LENGTH) + full_near_total(second, WIDTH) + budget * cap;
    let upper = (1..=4)
        .map(|slope| {
            let offset = slope * (slope - 1) / 2;
            (slope * core
                + offset * budget
                + error
                + ends
                    .iter()
                    .map(|end| end.best[slope as usize - 1])
                    .sum::<i32>())
            .div_euclid(slope)
        })
        .min()
        .unwrap();
    (upper, ends.iter().map(|end| end.count).sum())
}

struct ShortGap {
    site: [i32; 2 * WIDTH + 4 * MARGIN + 1],
    long: [i32; 2 * WIDTH + 4 * MARGIN + 1],
    binary: [i32; WIDTH],
    caps: [i32; 4 * MARGIN],
    len: usize,
    stop: usize,
    far: i32,
    budget: i32,
    best: [i32; 4],
    count: usize,
}

impl ShortGap {
    fn new(block: Word, second: Word, length: usize, far: i32, budget: i32) -> Option<Self> {
        let stop = FULL_LENGTH + length;
        let len = stop + WIDTH;
        let mut gap = Self {
            site: [0; 2 * WIDTH + 4 * MARGIN + 1],
            long: [0; 2 * WIDTH + 4 * MARGIN + 1],
            binary: [0; WIDTH],
            caps: [0; 4 * MARGIN],
            len,
            stop,
            far,
            budget,
            best: [i32::MIN / 4; 4],
            count: 0,
        };
        for i in 0..FULL_LENGTH {
            gap.site[i] = digit(block, i);
        }
        for i in 0..WIDTH {
            gap.site[stop + i] = digit(second, i);
        }
        for d in 1..len {
            gap.long[d] = (0..len - d).map(|i| gap.site[i] * gap.site[i + d]).sum();
            if d < WIDTH {
                gap.binary[d] = (0..len - d)
                    .map(|i| (gap.site[i] + gap.site[i + d] - 2).max(0))
                    .sum();
                if gap.binary[d] > binary_overlap(d) as i32 {
                    return None;
                }
            } else if gap.long[d] > 4 {
                return None;
            }
        }
        for i in FULL_LENGTH..stop {
            for v in (1..=2).rev() {
                if gap.allowed(i, v) {
                    gap.caps[i - FULL_LENGTH] = v;
                    break;
                }
            }
        }
        Some(gap)
    }

    fn pair(&self, at: usize, lag: usize) -> (i32, i32) {
        (
            if lag <= at { self.site[at - lag] } else { 0 },
            if at + lag < self.len {
                self.site[at + lag]
            } else {
                0
            },
        )
    }

    fn allowed(&self, at: usize, v: i32) -> bool {
        let first = (at + 1).saturating_sub(WIDTH);
        let last = at.min(self.len - WIDTH);
        if (first..=last).any(|i| self.site[i..i + WIDTH].iter().sum::<i32>() + v > 8) {
            return false;
        }
        (1..self.len).all(|d| {
            let (a, b) = self.pair(at, d);
            if d < WIDTH {
                self.binary[d] + (a + v - 2).max(0) + (b + v - 2).max(0) <= binary_overlap(d) as i32
            } else {
                self.long[d] + v * (a + b) <= 4
            }
        })
    }

    fn shift(&mut self, at: usize, v: i32, direction: i32) {
        if v == 0 {
            return;
        }
        for d in 1..self.len {
            let (a, b) = self.pair(at, d);
            self.long[d] += direction * v * (a + b);
            if d < WIDTH {
                self.binary[d] += direction * ((a + v - 2).max(0) + (b + v - 2).max(0));
            }
        }
    }

    fn relaxed(&self, start: usize, chosen_mass: i32) -> [i32; 4] {
        let unassigned = self.budget - chosen_mass;
        let gap_length = self.stop - FULL_LENGTH;
        let long_pairs = 4 * gap_length.saturating_sub(WIDTH);
        let excess = (0..=self.budget as usize)
            .take_while(|extra| extra * (extra + 1) / 2 <= long_pairs)
            .last()
            .unwrap();
        let capacity = unassigned.min((8 + excess as i32 - chosen_mass).max(0));
        let square: i32 = self.site[..self.len].iter().map(|p| p * p).sum();
        let fixed = square + 2 * self.long[1..WIDTH].iter().sum::<i32>();
        let error: i32 = (WIDTH..=2 * MARGIN)
            .map(|d| (4 - self.long[d]) * (self.far - 1).min((2 * (2 * WIDTH - 1 - d)) as i32))
            .sum();
        std::array::from_fn(|i| {
            let slope = (i + 1) as i32;
            let intercept = slope * (slope - 1) / 2;
            let mut choices = Vec::new();
            for position in start..self.stop {
                let max_count = self.caps[position - FULL_LENGTH];
                if max_count == 0 {
                    continue;
                }
                let range = position - MARGIN..=position + MARGIN;
                let mix: i32 = range.clone().map(|j| self.site[j]).sum();
                let local_max: i32 = range
                    .filter(|&j| (start..self.stop).contains(&j))
                    .map(|j| self.caps[j - FULL_LENGTH])
                    .sum();
                let inside = local_max.min(15 - mix);
                let penalty: i32 = (WIDTH..=2 * MARGIN)
                    .map(|d| {
                        let (a, b) = self.pair(position, d);
                        (a + b) * (self.far - 1).min((2 * (2 * WIDTH - 1 - d)) as i32)
                    })
                    .sum();
                let reward = slope * (inside + 2 * mix - self.far) - intercept - penalty;
                if reward > 0 {
                    choices.extend(std::iter::repeat_n(reward, max_count as usize));
                }
            }
            choices.sort_unstable_by(|a, b| b.cmp(a));
            slope * (fixed + unassigned * self.far)
                + intercept * unassigned
                + error
                + choices.iter().take(capacity as usize).sum::<i32>()
        })
    }
    fn visit(&mut self, at: usize, mass: i32, end: &[i32; 4], pruned: &mut i32) {
        if at > FULL_LENGTH && at < self.stop && (at - FULL_LENGTH) % 5 == 0 {
            let scores = self.relaxed(at, mass);
            let candidate = (0..4)
                .map(|i| (scores[i] + end[i]).div_euclid((i + 1) as i32))
                .min()
                .unwrap();
            if candidate < REQUIRED as i32 {
                *pruned = (*pruned).max(candidate);
                return;
            }
        }
        if at == self.stop {
            self.count += 1;
            let square: i32 = self.site[..self.len].iter().map(|p| p * p).sum();
            let hull_k = square + 2 * self.long[1..WIDTH].iter().sum::<i32>();
            let t: i32 = (WIDTH..=2 * MARGIN)
                .map(|d| (4 - self.long[d]) * (self.far - 1).min((2 * (2 * WIDTH - 1 - d)) as i32))
                .sum();
            let remaining = self.budget - mass;
            for slope in 1..=4 {
                let slope = slope as i32;
                let value = slope * (hull_k + remaining * self.far)
                    + slope * (slope - 1) / 2 * remaining
                    + t;
                self.best[slope as usize - 1] = self.best[slope as usize - 1].max(value);
            }
            return;
        }
        for v in 0..=self.caps[at - FULL_LENGTH].min(self.budget - mass) {
            if !self.allowed(at, v) {
                continue;
            }
            self.shift(at, v, 1);
            self.site[at] = v;
            self.visit(at + 1, mass + v, end, pruned);
            self.site[at] = 0;
            self.shift(at, v, -1);
        }
    }
}

fn short_two_block_bound(block: Word, second: Word, third_cap: u32) -> (i32, usize) {
    let budget = (WEIGHT - block.mass() - second.mass()) as i32;
    let cap = third_cap as i32;
    let mut result = (0, 0);
    for (block, second) in [
        (block, second),
        (block.reverse(FULL_LENGTH), second.reverse(WIDTH)),
    ] {
        let mut left = TwoBlockEnd::new(
            block.reverse(FULL_LENGTH),
            FULL_LENGTH,
            second.reverse(WIDTH),
            WIDTH,
            8,
            8,
            cap,
            cap,
            budget,
        );
        let mut right = TwoBlockEnd::new(second, WIDTH, block, FULL_LENGTH, 8, 8, cap, cap, budget);
        left.visit(FULL_LENGTH, 0);
        right.visit(WIDTH, 0);
        result.1 += left.count + right.count;
        for length in MARGIN..4 * MARGIN {
            let Some(mut gap) = ShortGap::new(block, second, length, cap, budget) else {
                continue;
            };
            let relaxed = gap.relaxed(FULL_LENGTH, 0);
            let relaxed_cut = (1..=4)
                .map(|slope| {
                    let i = slope as usize - 1;
                    (relaxed[i] + left.best[i] + right.best[i]).div_euclid(slope)
                })
                .min()
                .unwrap();
            if relaxed_cut < REQUIRED as i32 {
                result.0 = result.0.max(relaxed_cut);
                continue;
            }
            let end = std::array::from_fn(|i| left.best[i] + right.best[i]);
            gap.visit(FULL_LENGTH, 0, &end, &mut result.0);
            result.1 += gap.count;
            let cut = (1..=4)
                .map(|slope| {
                    let i = slope as usize - 1;
                    (gap.best[i] + left.best[i] + right.best[i]).div_euclid(slope)
                })
                .min()
                .unwrap();
            result.0 = result.0.max(cut);
        }
    }
    result
}

fn main() {
    let mut words_by_mass = vec![Vec::new(); 2 * WIDTH + 1];
    for i in 0..3_u32.pow(WIDTH as u32) {
        let word = Word::from_ternary(i, WIDTH);
        if valid(word, WIDTH, WEIGHT) && word.mass() <= 8 {
            words_by_mass[word.mass() as usize].push(word);
        }
    }
    let path = std::env::args().nth(1).expect("joint-lift edge list");
    let edge_list = std::fs::read_to_string(path).unwrap();
    let parse = |text: &str| {
        let (positive, double) = text.split_once(',').unwrap();
        Word {
            positive: positive.parse().unwrap(),
            double: double.parse().unwrap(),
        }
    };
    let mut choices = 0;
    let mut surviving = 0;
    let mut middle_max = 0;
    let mut short_max = 0;
    let mut visits = 0;
    let mut cap_counts = [0usize; 9];
    for row in edge_list.lines() {
        let (first, second) = row.split_once(' ').unwrap();
        let (first, second) = (parse(first), parse(second));
        assert!(valid(first, WIDTH, 8) && valid(second, WIDTH, 8));
        assert!(first.mass() == 8 && second.mass() == 8 && far_compatible(first, second));
        choices += 1;
        let cap = (1..=8)
            .rev()
            .find(|&mass| {
                words_by_mass[mass]
                    .iter()
                    .any(|&word| far_compatible(first, word) && far_compatible(second, word))
            })
            .unwrap_or(1) as u32;
        cap_counts[cap as usize] += 1;
        let (middle, c1) = middle_two_block_bound(first, second, cap);
        let (short, c2) = short_two_block_bound(first, second, cap);
        visits += c1 + c2;
        middle_max = middle_max.max(middle);
        short_max = short_max.max(short);
        if middle.max(short) >= REQUIRED as i32 {
            surviving += 1;
            println!("unresolved pair {first:?} {second:?} third_cap={cap} middle={middle} short={short}");
        }
        if choices % 25 == 0 {
            eprintln!("checked pair {choices}, surviving {surviving}, middle max {middle_max}, short max {short_max}");
        }
    }
    println!("pairs={choices} middle_max={middle_max} short_max={short_max} surviving={surviving} cap_counts={cap_counts:?} visits={visits}");
    assert_eq!(choices, 2_090);
}
