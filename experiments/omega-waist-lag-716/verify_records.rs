use super::{
    field, profile, reflection_order, verify_attained_bound, verify_closed_scan, verify_route,
};
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::Path;

fn read(directory: &Path, file: &str) -> String {
    let path = directory.join(file);
    fs::read_to_string(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()))
}

fn terminal(record: &str) -> &str {
    record.lines().last().expect("empty search record")
}

fn verify_ranges(directory: &Path) {
    let mut rows = include_str!("ranges.tsv").lines().peekable();
    for mass in ["9", "10", "11"] {
        let (_, count, default_cap) = profile(mass);
        let order = reflection_order(mass.parse().unwrap());
        assert_eq!(order.len(), count);
        let mut next = 1;
        while let Some(line) = rows.next_if(|row| row.split('\t').next() == Some(mass)) {
            let fields: Vec<_> = line.split('\t').collect();
            let [_, first, last, kind, files @ ..] = fields.as_slice() else {
                panic!("invalid range row {line}");
            };
            let first: usize = first.parse().unwrap();
            let last: usize = last.parse().unwrap();
            assert_eq!(first, next, "nonconsecutive range for mass {mass}");
            assert!(first <= last && last <= count);
            match (*kind, files) {
                ("route", [name]) => {
                    assert_eq!(verify_route(&directory.join(name), mass, first, last), last)
                }
                ("scan", [name]) => {
                    let record = read(directory, name);
                    assert!(terminal(&record).starts_with(&format!("m={mass} ")));
                    verify_closed_scan(terminal(&record), first, last);
                }
                ("prefix", [name]) => {
                    // A first-residual record inherits its start from the scan's filename.
                    assert!(name.starts_with(&format!("mass{mass}-{first}-")));
                    let record = read(directory, name);
                    let status = terminal(&record);
                    assert!(status.starts_with("first_residual "));
                    assert_eq!(field(status, "representative="), last + 1);
                    assert_eq!(
                        (field(status, "occupied="), field(status, "doubled=")),
                        order[last]
                    );
                }
                ("anchor", [lower, scan, attained @ ..]) => {
                    assert_eq!(first, last);
                    let lower: usize = lower.parse().unwrap();
                    let record = read(directory, scan);
                    assert!(terminal(&record).starts_with(&format!("m={mass} ")));
                    verify_closed_scan(terminal(&record), first, last);
                    let (positive, double) = order[first - 1];
                    // The shared lift census caps mass eleven at seven. At
                    // mass ten, the two covers of anchor 12139 also give seven.
                    let cap = if mass == "11" || (mass == "10" && first == 12139) {
                        7
                    } else {
                        default_cap
                    };
                    assert_eq!(attained.len(), cap - lower);
                    for (index, name) in attained.iter().enumerate() {
                        let record = read(directory, name);
                        verify_attained_bound(
                            terminal(&record),
                            &positive.to_string(),
                            &double.to_string(),
                            lower + index + 1,
                            first,
                        );
                    }
                }
                _ => panic!("invalid range row {line}"),
            }
            next = last + 1;
        }
        assert_eq!(next, count + 1);
        println!("mass={mass} consecutive={count}/{count}");
    }
    assert!(rows.next().is_none());
}

fn verify_pairs(directory: &Path) {
    let list = read(directory, "liftable-pairs.txt");
    let pairs: Vec<_> = list.lines().collect();
    assert_eq!(pairs.len(), 48_410);
    let mut residuals = BTreeSet::new();
    for (first, last) in [
        (1, 1000),
        (1001, 13000),
        (13001, 25000),
        (25001, 37000),
        (37001, 48410),
    ] {
        let record = read(directory, &format!("final-pair-{first}-{last}.txt"));
        let footer = terminal(&record);
        assert_eq!(field(footer, "first="), first);
        assert_eq!(field(footer, "last="), last);
        assert_eq!(field(footer, "pairs="), last - first + 1);
        let mut survivors = 0;
        for row in record.lines().take_while(|line| line.starts_with("pair=")) {
            let index = field(row, "pair=");
            assert!((first..=last).contains(&index));
            assert!(row
                .strip_prefix(&format!("pair={index} {} ", pairs[index - 1]))
                .is_some());
            assert!(field(row, "middle=").max(field(row, "short=")) >= 548);
            assert!(residuals.insert(index));
            survivors += 1;
        }
        assert_eq!(survivors, field(footer, "survivors="));
    }
    assert_eq!(residuals.len(), 152);
    let mut checked = BTreeMap::new();
    for (file, count) in [
        ("final-pair-delta.txt", 128),
        ("final-pair-two-spans.txt", 24),
    ] {
        let record = read(directory, file);
        assert_eq!(field(terminal(&record), "pairs="), count);
        assert_eq!(field(terminal(&record), "survivors="), 0);
        assert_eq!(record.lines().count(), count + 1);
        for row in record.lines().take(count) {
            let index = field(row, "pair=");
            assert!(row
                .strip_prefix(&format!("pair={index} {} ", pairs[index - 1]))
                .is_some());
            let bound = field(row, "middle=").max(field(row, "short="));
            assert!(bound < 548);
            assert!(checked.insert(index, bound).is_none());
        }
    }
    assert!(checked.keys().copied().eq(residuals));
    println!(
        "mass-eight separated pairs={} refined={} maximum_refined={}",
        pairs.len(),
        checked.len(),
        checked.values().max().unwrap()
    );
}

fn verify_heavy_windows(directory: &Path) {
    for (mass, expected) in [(12, 7), (13, 4), (14, 29), (15, 18), (16, 57)] {
        let scan = read(directory, &format!("mass-{mass}.txt"));
        assert!(terminal(&scan).starts_with(&format!("m={mass} ")));
        assert_eq!(field(terminal(&scan), "split_survivors="), expected);
        let blocks: BTreeSet<_> = scan
            .lines()
            .filter_map(|line| {
                let masks = line.strip_prefix("split residual ")?.split_once(" far=")?.0;
                Some(masks)
            })
            .collect();
        assert_eq!(blocks.len(), expected);
        let refinement = read(directory, &format!("mass-{mass}-lift.txt"));
        let status = terminal(&refinement);
        assert_eq!(field(status, "checked="), blocks.len());
        assert_eq!(field(status, "open="), 0);
        let maximum = field(status, "maximum_closed=");
        assert!(maximum < 548);
        println!("mass={mass} refined={expected} maximum_refined={maximum}");
    }
}

pub(super) fn check(directory: &Path) {
    verify_ranges(directory);
    verify_pairs(directory);
    verify_heavy_windows(directory);
}
