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


fn far_compatible(left: Word, right: Word) -> bool {
    (0..WIDTH).all(|offset| {
        left.product(right.shr(offset)) <= 4
            && (offset == 0 || right.product(left.shr(offset)) <= 4)
    })
}

fn main() {
    let mut grouped = vec![Vec::new(); 2 * WIDTH + 1];
    for code in 0..3_u32.pow(WIDTH as u32) {
        let word = Word::from_ternary(code, WIDTH);
        if valid(word, WIDTH, WEIGHT) {
            grouped[word.mass() as usize].push(word);
        }
    }
    println!("census={:?}", grouped.iter().map(Vec::len).collect::<Vec<_>>());
    for mass in 8..grouped.len() {
        let words = &grouped[mass];
        let mut graph = vec![Vec::new(); words.len()];
        for (i, &first) in words.iter().enumerate() {
            for (j, &second) in words.iter().enumerate().skip(i + 1) {
                if far_compatible(first, second) {
                    graph[i].push(j);
                }
            }
        }
        let mut triangles = 0_usize;
        let mut four_cliques = 0_usize;
        for neighbors in &graph {
            for (offset, &j) in neighbors.iter().enumerate() {
                for (position, &k) in neighbors.iter().enumerate().skip(offset + 1) {
                    if graph[j].binary_search(&k).is_ok() {
                        triangles += 1;
                        for &l in &neighbors[position + 1..] {
                            if graph[j].binary_search(&l).is_ok() && graph[k].binary_search(&l).is_ok() {
                                four_cliques += 1;
                            }
                        }
                    }
                }
            }
        }
        println!("mass={mass} words={} edges={} triangles={triangles} four_cliques={four_cliques}",words.len(),graph.iter().map(Vec::len).sum::<usize>());
    }
}
