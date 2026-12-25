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

#[derive(Clone)]
struct Signs {
    value: [i8; WIDTH],
    overlap: [u32; WIDTH],
}

fn signs(word: Word) -> Vec<Signs> {
    let digit: [u32; WIDTH] = std::array::from_fn(|i| word.shr(i).prefix(1).mass());
    let singles: Vec<_> = (0..WIDTH).filter(|&i| digit[i] == 1).collect();
    let mut variants = Vec::new();
    for subset in 0..(1 << singles.len().saturating_sub(1)) {
        let mut value = [0; WIDTH];
        for (index, &site) in singles.iter().enumerate() {
            value[site] = if index == 0 || subset >> (index - 1) & 1 == 0 {
                1
            } else {
                -1
            };
        }
        let overlap = std::array::from_fn(|d| {
            (0..WIDTH - d)
                .map(|i| {
                    let j = i + d;
                    match (digit[i], digit[j]) {
                        (2, b) => b,
                        (a, 2) => a,
                        (1, 1) => u32::from(value[i] == value[j]),
                        _ => 0,
                    }
                })
                .sum()
        });
        if (1..WIDTH).all(|d| overlap[d] <= binary_overlap(d)) {
            variants.push(Signs { value, overlap });
        }
    }
    variants
}

struct Cross {
    sign_pairs: Vec<(usize, usize)>,
    bound: i32,
}

fn cross_conditions(a: Word, b: Word) -> Vec<Cross> {
    let mut conditions = Vec::new();
    for offset in -(MARGIN as isize)..=MARGIN as isize {
        let mut folded = 0;
        let mut sign_pairs = Vec::new();
        for i in 0..WIDTH {
            let j = i as isize + offset;
            if j < 0 || j >= WIDTH as isize {
                continue;
            }
            let j = j as usize;
            let u = a.shr(i).prefix(1).mass() as i32;
            let v = b.shr(j).prefix(1).mass() as i32;
            folded += u * v;
            if u == 1 && v == 1 {
                sign_pairs.push((i, j));
            }
        }
        assert!(folded <= 4);
        if folded > 2 {
            conditions.push(Cross {
                sign_pairs,
                bound: 4 - folded,
            });
        }
    }
    conditions
}

fn meets(a: &Signs, b: &Signs, tests: &[Cross]) -> bool {
    tests.iter().all(|test| {
        test.sign_pairs
            .iter()
            .map(|&(i, j)| i32::from(a.value[i] * b.value[j]))
            .sum::<i32>()
            .abs()
            <= test.bound
    })
}

fn pair_budget(a: &Signs, b: &Signs) -> bool {
    (1..WIDTH).all(|d| a.overlap[d] + b.overlap[d] <= binary_overlap(d))
}

fn word_list(mass: u32) -> Vec<Word> {
    (0..3_u32.pow(WIDTH as u32))
        .map(|i| Word::from_ternary(i, WIDTH))
        .filter(|&w| w.mass() == mass && valid(w, WIDTH, WEIGHT))
        .collect()
}

fn parse(s: &str) -> Word {
    let val = |name: &str| {
        s.split_once(name)
            .unwrap()
            .1
            .split(|c: char| !c.is_ascii_digit())
            .next()
            .unwrap()
            .parse()
            .unwrap()
    };
    Word {
        positive: val("positive: "),
        double: val("double: "),
    }
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let expected = std::fs::read_to_string(&args[1]).unwrap();
    let mut rows = expected.lines();
    let words = word_list(8);
    let mut cache = std::collections::HashMap::new();
    let mut checked = 0;
    let mut accepted = 0;
    for (i, &a) in words.iter().enumerate() {
        for (j, &b) in words.iter().enumerate().skip(i + 1) {
            if !far_compatible(a, b) {
                continue;
            }
            checked += 1;
            cache.entry(i).or_insert_with(|| signs(a));
            cache.entry(j).or_insert_with(|| signs(b));
            let tests = cross_conditions(a, b);
            if cache[&i].iter().any(|x| {
                cache[&j]
                    .iter()
                    .any(|y| pair_budget(x, y) && meets(x, y, &tests))
            }) {
                assert_eq!(
                    rows.next().unwrap(),
                    format!("{},{} {},{}", a.positive, a.double, b.positive, b.double)
                );
                accepted += 1;
            }
        }
    }
    assert!(rows.next().is_none());
    let candidates = std::fs::read_to_string(&args[2]).unwrap();
    let third = std::fs::read_to_string(&args[3]).unwrap();
    let mut classes = third.lines();
    let small = word_list(7);
    let mut counts = [0; 2];
    for line in candidates
        .lines()
        .filter(|s| s.starts_with("unresolved pair"))
    {
        let (a, b) = line.split_once("} Word").unwrap();
        let (a, b) = (parse(a), parse(b));
        let aa = signs(a);
        let bb = signs(b);
        let pair_tests = cross_conditions(a, b);
        let pair_lifts: Vec<_> = aa
            .iter()
            .flat_map(|x| bb.iter().map(move |y| (x, y)))
            .filter(|(x, y)| pair_budget(x, y) && meets(x, y, &pair_tests))
            .collect();
        let number = small
            .iter()
            .copied()
            .filter(|&c| {
                if !far_compatible(a, c) || !far_compatible(b, c) {
                    return false;
                }
                let first = cross_conditions(a, c);
                let second = cross_conditions(b, c);
                signs(c).iter().any(|z| {
                    pair_lifts.iter().any(|(x, y)| {
                        (1..WIDTH).all(|d| {
                            x.overlap[d] + y.overlap[d] + z.overlap[d] <= binary_overlap(d)
                        }) && meets(x, z, &first)
                            && meets(y, z, &second)
                    })
                })
            })
            .count();
        assert_eq!(
            classes.next().unwrap(),
            format!(
                "{},{} {},{} mass7={number} edges=0",
                a.positive, a.double, b.positive, b.double
            )
        );
        counts[number] += 1;
    }
    assert!(classes.next().is_none());
    println!("checked={checked} jointly_liftable={accepted} third_class_counts={counts:?}");
}
