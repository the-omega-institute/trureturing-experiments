use std::{
    collections::{BTreeMap, BTreeSet},
    env,
    error::Error,
    fmt::Write as _,
    fs,
    path::Path,
};

type Result<T> = std::result::Result<T, Box<dyn Error>>;
const FIRST: usize = 512;
const END: usize = 8192;
const NODES: usize = 100;
const WINDOW: usize = 513;
const LETTERS: usize = 3753;

#[derive(Clone, Debug, PartialEq, Eq)]
struct Config {
    state: u8,
    left: Vec<u8>,
    right: Vec<u8>,
}

impl Config {
    fn near(&self) -> [u64; 5] {
        [
            u64::from(self.state),
            u64::from(!self.left.is_empty()),
            self.left.first().copied().unwrap_or(0).into(),
            u64::from(!self.right.is_empty()),
            self.right.first().copied().unwrap_or(0).into(),
        ]
    }
}

#[derive(Clone, Debug)]
struct Accepted {
    ticks: usize,
    next: u8,
    left: Vec<u8>,
    right: Vec<u8>,
    operation: u64,
}

fn expect(holds: bool, message: impl FnOnce() -> String) -> Result<()> {
    if holds {
        Ok(())
    } else {
        Err(message().into())
    }
}

fn operand(field: &str, previous: &[u64]) -> Result<u64> {
    if let Some(reference) = field.strip_prefix('$') {
        return previous
            .get(reference.parse::<usize>()?)
            .copied()
            .ok_or_else(|| format!("reference {field} is not an earlier node").into());
    }
    if let Some(hex) = field.strip_prefix("0x") {
        return Ok(u64::from_str_radix(hex, 16)?);
    }
    Ok(field.parse()?)
}

fn arithmetic(op: &str, x: u64, y: u64) -> Result<u64> {
    Ok(match op {
        "plus" => x.wrapping_add(y),
        "minus" => x.wrapping_sub(y),
        "and" => x & y,
        "or" => x | y,
        "xor" => x ^ y,
        "neg" => x.wrapping_neg(),
        "shl" if y >= 64 => 0,
        "shr" if y >= 64 => 0,
        "shl" => x << y,
        "shr" => x >> y,
        _ => return Err(format!("unexpected fixed graph operation {op}").into()),
    })
}

fn graph_words(source: &str) -> Result<(Vec<u64>, String)> {
    let mut words = Vec::with_capacity(NODES);
    let mut goal = String::new();
    for line in source.lines() {
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        let fields: Vec<_> = line.split_ascii_whitespace().collect();
        let [op, x, y, "0"] = fields[..] else {
            return Err(format!("invalid fixed graph node {line}").into());
        };
        let x = operand(x, &words)?;
        let y = operand(y, &words)?;
        let value = arithmetic(op, x, y)?;
        writeln!(goal, "{op} {x} {y} 0 {value}")?;
        words.push(value);
    }
    expect(words.len() == NODES, || format!("expected {NODES} nodes"))?;
    Ok((words, goal))
}

fn near_cells(length: u64, word: u64) -> Result<Vec<u8>> {
    expect(length <= 2 && word < (1 << (2 * length)), || {
        format!("invalid projected output length={length} word={word}")
    })?;
    Ok((0..length).map(|i| ((word >> (2 * i)) & 3) as u8).collect())
}

fn read_graphs(root: &Path) -> Result<BTreeMap<[u64; 5], Accepted>> {
    let index = fs::read_to_string(root.join("graph-sources.tsv"))?;
    let paths: BTreeMap<_, _> = index
        .lines()
        .filter_map(|row| row.split_once('\t'))
        .collect();
    let mut graphs = BTreeMap::new();
    let mut sources = BTreeSet::new();
    for line in fs::read_to_string(root.join("both-heads.histogram"))?.lines() {
        let fields: Vec<u64> = line
            .split_ascii_whitespace()
            .map(str::parse)
            .collect::<std::result::Result<_, _>>()?;
        let [ticks, state, left_len, left, right_len, right] = fields[..] else {
            return Err("invalid histogram".into());
        };
        let key = [state, left_len, left, right_len, right];
        let name = format!("{state}-{left_len}-{left}-{right_len}-{right}");
        let dir = Path::new(
            *paths
                .get(name.as_str())
                .ok_or("missing accepted graph source")?,
        );
        let reused = dir != root.join("graphs").join(&name);
        let checks = [
            "emitter",
            "compiler",
            "mm1",
            "kernel-rust",
            "kernel-c",
            "receive",
            "rustc",
            "execute",
        ];
        for check in checks.into_iter().chain(reused.then_some("business")) {
            expect(
                fs::read_to_string(dir.join(format!("{check}.exit")))?.trim() == "0",
                || format!("{name} missing a successful {check}"),
            )?;
        }
        let input = fs::read_to_string(dir.join("program.o64"))?;
        expect(sources.insert(input.clone()), || {
            format!("{name} duplicate source bytes")
        })?;
        let (words, goal) = graph_words(&input)?;
        expect(
            fs::read_to_string(dir.join("execute.stdout"))? == goal,
            || format!("{name} execution differs from independent source-row evaluation"),
        )?;
        let independent = dir.join("independent.goal");
        if reused {
            expect(fs::read_to_string(independent)? == goal, || {
                format!("{name} prior accepted graph's goal changed")
            })?;
        } else {
            fs::write(independent, goal)?;
        }
        expect(
            words[..5] == key && words[13] == right && words[33] < 6 && words[43] == 0,
            || format!("{name} incorrect graph boundary or selector"),
        )?;
        let guards = [5, 7, 8, 10, 12, 87, 89, 90, 92, 94, 99];
        expect(guards.into_iter().all(|i| words[i] == 0), || {
            format!("{name} nonzero extent or state guard")
        })?;
        let graph = Accepted {
            ticks: ticks.try_into()?,
            next: words[33].try_into()?,
            left: near_cells(words[71], words[76])?,
            right: near_cells(words[81], words[86])?,
            operation: words[39],
        };
        expect(graphs.insert(key, graph).is_none(), || {
            format!("duplicate key {name}")
        })?;
    }
    Ok(graphs)
}

fn cell_bytes(encoded: &str) -> Result<Vec<u8>> {
    encoded
        .bytes()
        .map(|symbol| match symbol {
            b'0'..=b'3' => Ok(symbol - b'0'),
            _ => Err(format!("illegal tape word: {symbol}").into()),
        })
        .collect()
}

fn config(line: &str, index: usize) -> Result<Config> {
    let fields: Vec<_> = line.split('\t').collect();
    let [i, offset, state, left, right] = fields[..] else {
        return Err("malformed reference boundary".into());
    };
    expect(i.parse::<usize>()? == index, || {
        format!("wrong boundary {index}")
    })?;
    let c = Config {
        state: state.parse()?,
        left: cell_bytes(left)?,
        right: cell_bytes(right)?,
    };
    expect(offset.parse::<isize>()? == head_offset(&c), || {
        format!("wrong head index {index}")
    })?;
    Ok(c)
}

fn head_offset(c: &Config) -> isize {
    WINDOW as isize - c.right.len() as isize
}

// Original BiTagInput.aRule, final list with separators, reversed by load.
fn initial_window() -> Config {
    let mut left = vec![3; 3];
    for a in 0..LETTERS {
        left.push(3);
        left.extend(std::iter::repeat_n(2, 12 * a + 2));
        left.extend([3; 5]);
        if a + 1 < LETTERS {
            left.extend([3; 2]);
        }
        if left.len() >= WINDOW {
            break;
        }
    }
    left.truncate(WINDOW);
    Config {
        state: 0,
        left,
        right: vec![1; WINDOW],
    }
}

// Read separately from WordNetwork/Simulation.lean. An operation code is
// 4 + written for left, 8 + written for right. The unique halt is q5/blank.
const ROM: [[(u8, u64); 4]; 6] = [
    [(0, 7), (0, 6), (0, 5), (1, 8)],
    [(4, 10), (1, 10), (0, 10), (1, 8)],
    [(2, 7), (4, 5), (2, 5), (4, 7)],
    [(4, 8), (3, 10), (1, 9), (3, 8)],
    [(2, 5), (5, 10), (5, 5), (4, 11)],
    [(0, 13), (4, 10), (3, 5), (0, 10)],
];

fn step(c: &Config) -> Result<(Config, u64)> {
    expect(!c.left.is_empty() && !c.right.is_empty(), || {
        "window exhausted".to_owned()
    })?;
    let (next, op) = ROM[usize::from(c.state)][usize::from(c.right[0])];
    let written = (op % 4) as u8;
    let mut out = c.clone();
    match op {
        4..=7 => {
            out.right[0] = written;
            out.right.insert(0, out.left.remove(0));
        }
        8..=11 => {
            out.right.remove(0);
            out.left.insert(0, written);
        }
        _ => return Err("halt was reached before cutoff".into()),
    }
    out.state = next;
    Ok((out, op))
}

fn main() -> Result<()> {
    let args: Vec<_> = env::args().collect();
    let [_, root, mode, boundaries_file] = &args[..] else {
        return Err("usage: audit STATE_DIR plan|accept BOUNDARIES_TSV".into());
    };
    let root = Path::new(root);
    let graphs = match mode.as_str() {
        "plan" => None,
        "accept" => Some(read_graphs(root)?),
        _ => return Err("invalid audit mode".into()),
    };
    let boundaries = fs::read_to_string(boundaries_file)?;
    let mut boundaries = boundaries.lines();
    let initial = fs::read_to_string(root.join("boundary-0.tsv"))?;
    expect(
        config(initial.trim_end_matches('\n'), 0)? == initial_window(),
        || "independent original load differs from the proved initial window".to_owned(),
    )?;
    let split = fs::read_to_string(root.join("boundary-512.tsv"))?;
    expect(
        boundaries.next() == Some(split.trim_end_matches('\n')),
        || "segment did not start at the fixed accepted boundary 512".to_owned(),
    )?;
    let mut current = config(split.trim_end_matches('\n'), FIRST)?;
    let mut histogram = BTreeMap::new();
    let mut references = String::new();
    let mut offsets = (head_offset(&current), head_offset(&current));
    let mut touched = offsets;
    for i in FIRST..END {
        let head = head_offset(&current);
        offsets.0 = offsets.0.min(head);
        offsets.1 = offsets.1.max(head);
        let key @ [q, ll, l, rl, r] = current.near();
        let (plain, operation) = step(&current)?;
        if operation < 8 {
            touched.0 = touched.0.min(head - 1);
        }
        touched.0 = touched.0.min(head);
        touched.1 = touched.1.max(head);
        let next = if let Some(graphs) = &graphs {
            let graph = graphs
                .get(&key)
                .ok_or_else(|| format!("missing accepted graph at {i}"))?;
            expect(graph.operation == operation, || {
                format!("original action mismatch at {i}")
            })?;
            let mut left = graph.left.clone();
            let mut right = graph.right.clone();
            left.extend_from_slice(&current.left[1..]);
            right.extend_from_slice(&current.right[1..]);
            Config {
                state: graph.next,
                left,
                right,
            }
        } else {
            plain.clone()
        };
        let expected = config(boundaries.next().ok_or("short bounded trace")?, i + 1)?;
        expect(next == plain && next == expected, || {
            format!("full bounded boundary mismatch at {}", i + 1)
        })?;
        *histogram.entry(key).or_insert(0usize) += 1;
        writeln!(references, "{i}\t{q}-{ll}-{l}-{rl}-{r}")?;
        current = next;
    }
    expect(boundaries.next().is_none(), || {
        "an extra boundary follows the cutoff".to_owned()
    })?;
    let ending = fs::read_to_string(root.join("boundary-8192.tsv"))?;
    expect(
        current == config(ending.trim_end_matches('\n'), END)?,
        || "terminal known window differs from the fixed Lean endpoint".to_owned(),
    )?;
    if let Some(graphs) = &graphs {
        expect(
            graphs.len() == histogram.len()
                && graphs
                    .iter()
                    .all(|(key, graph)| histogram[key] == graph.ticks),
            || "accepted graph count differs from row references".to_owned(),
        )?;
        fs::write(root.join("graph-references.tsv"), references)?;
    } else {
        let mut output = String::new();
        for ([q, ll, l, rl, r], count) in &histogram {
            writeln!(output, "{count} {q} {ll} {l} {rl} {r}")?;
        }
        fs::write(root.join("both-heads.histogram"), output)?;
    }
    println!(
        "mode={mode} boundaries={} continuation_ticks={} first_boundary={FIRST} last_boundary={END} distinct_graphs={}",
        END - FIRST + 1,
        END - FIRST,
        histogram.len()
    );
    println!(
        "scan_interval={offsets:?} touched_interval={touched:?} final_offset={} final_state={} next_scan={} bounded_tape_sides={},{}",
        head_offset(&current), current.state, current.right[0], current.left.len(), current.right.len()
    );
    Ok(())
}
