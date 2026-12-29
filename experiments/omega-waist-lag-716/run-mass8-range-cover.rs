// Scan one interval and split each residual anchor at the largest possible
// separated window mass.
use std::fs;
use std::path::Path;
use std::process::{Command, Stdio};

mod verify_records;

fn run(program: &str, args: &[&str], interval: Option<(usize, usize)>, far_cap: Option<usize>, output: &str) -> String {
    let mut command = Command::new(format!("./{program}"));
    command.args(args);
    command.stderr(Stdio::inherit());
    command.env_remove("WAIST716_FAR_AT_MOST_SIX");
    command.env_remove("WAIST716_FAR_CAP");
    if let Some(cap) = far_cap {
        if cap == 6 { command.env("WAIST716_FAR_AT_MOST_SIX", "1"); }
        command.env("WAIST716_FAR_CAP", cap.to_string());
    }
    if let Some((first, last)) = interval {
        command.env("WAIST717_ANCHOR_START", (first - 1).to_string())
            .env("WAIST717_ANCHOR_LIMIT", last.to_string());
    }
    let result = command.output().unwrap();
    fs::write(output, &result.stdout).unwrap();
    if !result.status.success() {
        panic!("{program} failed at {output}");
    }
    String::from_utf8(result.stdout).unwrap()
}

fn field(line: &str, key: &str) -> usize {
    output_value(line, key).parse().unwrap()
}

fn output_value<'a>(line: &'a str, key: &str) -> &'a str {
    line.split_whitespace().find_map(|entry| entry.strip_prefix(key))
        .expect("required output field")
}

fn verify_closed_scan(status: &str, first: usize, last: usize) {
    assert_eq!(field(status, "anchor_start="), first - 1);
    assert_eq!(field(status, "anchor_stop="), last);
    assert_eq!(field(status, "split_survivors="), 0);
    let maximum = output_value(status, "split_max=");
    if maximum != "None" {
        let bound: i32 = maximum.strip_prefix("Some(").and_then(|value| value.strip_suffix(')'))
            .expect("split maximum must be None or Some(bound)").parse().unwrap();
        assert!(bound < 548, "interval {first} through {last} has split bound {bound}");
    }
}

fn verify_attained_bound(status: &str, occupied: &str, doubled: &str, mass: usize, anchor: usize) {
    if let Some(first) = status.strip_prefix("first=Word { positive: ") {
        let identity = format!("{occupied}, double: {doubled} }} ");
        assert!(first.starts_with(&identity), "wrong masks for anchor {anchor}");
        assert_eq!(field(status, "attained_far="), mass);
    } else {
        // The corrected mass-eight check uses the two numeric masks and
        // tests an attained mass of eight by construction.
        assert_eq!(mass, 8);
        let identity = format!("first={occupied},{doubled} ");
        assert!(status.starts_with(&identity), "wrong masks for anchor {anchor}");
    }
    assert!(
        field(status, "maximum=") < 548 && field(status, "survivors=") == 0,
        "anchor {anchor} still open at attained far {mass}"
    );
}

fn profile(mass: &str) -> (&'static str, usize, usize) {
    match mass {
        "8" => ("eight", 25743, 7),
        "9" => ("nine", 40682, 8),
        "10" => ("ten", 53955, 8),
        "11" => ("eleven", 58327, 9),
        "12" => ("twelve", 50148, 8),
        _ => panic!("expected a mass from eight through twelve"),
    }
}

fn recorded_far_cap(status: &str, limit: usize) -> usize {
    status
        .split_whitespace()
        .find_map(|entry| entry.strip_prefix("far_cap="))
        .map(|cap| cap.parse::<usize>().expect("integer anchor far cap"))
        .unwrap_or(limit)
        .min(limit)
}

fn reflection_order(mass: usize) -> Vec<(usize, usize)> {
    const WIDTH: usize = 13;
    let mut order = Vec::new();
    for mut value in 0..3_usize.pow(WIDTH as u32) {
        let mut digits = [0; WIDTH];
        for digit in &mut digits {
            *digit = value % 3;
            value /= 3;
        }
        if digits.iter().sum::<usize>() != mass {
            continue;
        }
        let masks = |digits: &[usize; WIDTH]| {
            digits.iter().enumerate().fold((0, 0), |(occupied, doubled), (i, &digit)| {
                (occupied | (usize::from(digit > 0) << i), doubled | (usize::from(digit == 2) << i))
            })
        };
        let word = masks(&digits);
        let mut reversed = digits;
        reversed.reverse();
        if word <= masks(&reversed) && (1..WIDTH).all(|lag| {
            let forced: usize = digits.iter().zip(&digits[lag..])
                .map(|(&a, &b)| (a + b).saturating_sub(2))
                .sum();
            forced <= 30 - 4 * lag.min(7)
        }) {
            order.push(word);
        }
    }
    order
}

// Check saved records and their coverage without rerunning the enumerations.
// Earlier representative reductions still require a separately certified prefix.
fn verify_route(directory: &Path, mass: &str, first: usize, last: usize) -> usize {
    let (label, count, far_limit) = profile(mass);
    assert!(1 <= first && first <= last && last <= count);
    let order = reflection_order(mass.parse().unwrap());
    assert_eq!(order.len(), count);
    let prefix = format!("mass{mass}-route-{first}-{last}");
    let read = |name: &str| {
        let path = directory.join(format!("{prefix}-{name}.txt"));
        let contents = fs::read_to_string(&path)
            .unwrap_or_else(|error| panic!("{}: {error}", path.display()));
        contents.lines().last().expect("empty certificate").to_owned()
    };
    let transcript = fs::read_to_string(directory.join("route.txt")).expect("read route transcript");
    let mut lines = transcript.lines().peekable();
    let mut cursor = first;
    let mut split_anchors = 0;
    let mut attained_branches = 0;
    let mut complete = false;
    let status_prefix = format!("m={mass} ");
    let completion = format!("complete mass-{label} interval {first} through {last}");
    while let Some(line) = lines.peek() {
        if *line == completion {
            assert_eq!(cursor, last + 1);
            lines.next();
            assert!(lines.next().is_none(), "unexpected records after completion");
            complete = true;
            break;
        }
        assert!(cursor <= last, "unexpected records after the final representative");
        let status = read(&format!("scan-{cursor}"));
        if status.starts_with(&status_prefix) {
            verify_closed_scan(&status, cursor, last);
            assert_eq!(lines.next(), Some(format!("closed interval {cursor} through {last}").as_str()));
            cursor = last + 1;
            continue;
        }
        assert!(status.starts_with("first_residual "));
        let anchor = field(&status, "representative=");
        assert!((cursor..=last).contains(&anchor));
        let (occupied, doubled) = order[anchor - 1];
        assert_eq!((field(&status, "occupied="), field(&status, "doubled=")), (occupied, doubled));
        if cursor < anchor {
            assert_eq!(lines.next(), Some(format!("closed interval {cursor} through {}", anchor - 1).as_str()));
            cursor = anchor;
            if lines.peek().is_none() {
                break;
            }
        }
        assert_eq!(lines.next(), Some(format!("closed anchor {anchor} occupied={occupied} doubled={doubled}").as_str()));
        let far = recorded_far_cap(&status, far_limit);
        for cap in (6..far.max(7)).rev() {
            let lower = read(&format!("anchor-{anchor}-cap{cap}"));
            let lower_closed = lower.starts_with(&status_prefix);
            if lower_closed {
                verify_closed_scan(&lower, anchor, anchor);
            } else {
                assert!(cap > 6 && lower.starts_with("first_residual "));
                assert_eq!(field(&lower, "representative="), anchor);
                assert_eq!((field(&lower, "occupied="), field(&lower, "doubled=")), (occupied, doubled));
            }
            if cap < far {
                let attained = read(&format!("anchor-{anchor}-far{}", cap + 1));
                verify_attained_bound(&attained, &occupied.to_string(), &doubled.to_string(), cap + 1, anchor);
                attained_branches += field(&attained, "pairs=");
            }
            if lower_closed {
                break;
            }
        }
        split_anchors += 1;
        cursor = anchor + 1;
    }
    println!("m={mass} first={first} last_verified={} split_anchors={split_anchors} attained_branches={attained_branches} complete={complete}", cursor - 1);
    cursor - 1
}

fn split_mass_eight(directory: &Path, first: usize, last: usize, verify_only: bool) -> usize {
    let order = reflection_order(8);
    assert!(1 <= first && first <= last && last <= order.len());
    assert_eq!(order.len(), profile("8").1);
    let prefix = format!("mass8-split-{first}-{last}");
    let certificate = |suffix: &str| directory.join(format!("{prefix}-{suffix}.txt"));
    let cap_six = certificate("cap6");
    if !verify_only && !cap_six.exists() {
        run("anchor-first", &["8"], Some((first, last)), Some(6), cap_six.to_str().unwrap());
    }
    let cap_six_result = fs::read_to_string(&cap_six).expect("read cap-six certificate");
    verify_closed_scan(cap_six_result.lines().last().expect("empty cap-six certificate"), first, last);

    // Two windows of mass eight at separated starts are already excluded.
    // Therefore the cap-six run and an attained-seven run for each anchor
    // exhaust the possibilities, without a cap-seven single-anchor run.
    let indices: std::collections::HashMap<_, _> = order.iter().copied()
        .enumerate().map(|(index, masks)| (masks, index + 1)).collect();
    let canonical = |(positive, double): (usize, usize)| {
        let reflected = (positive.reverse_bits() >> (usize::BITS - 13),
                         double.reverse_bits() >> (usize::BITS - 13));
        (positive, double).min(reflected)
    };
    let mut last_verified = first - 1;
    let mut attained_branches = 0;
    let mut reduced = 0;
    for anchor in first..=last {
        let (occupied, doubled) = order[anchor - 1];
        let path = certificate(&format!("anchor-{anchor}-far7"));
        if !path.exists() {
            let leading_empty = occupied.trailing_zeros();
            let positive = occupied >> leading_empty;
            let double = doubled >> leading_empty;
            let padding = positive.leading_zeros();
            // Move the support to the start in either orientation. A new
            // site entering the window cannot be occupied, by maximality.
            let compact = canonical((positive, double));
            let reverse_compact = canonical((positive.reverse_bits() >> padding,
                                             double.reverse_bits() >> padding));
            if indices[&compact].min(indices[&reverse_compact]) < anchor {
                reduced += 1;
                last_verified = anchor;
                continue;
            }
        }
        if !verify_only && !path.exists() {
            run("attained-seven-cover", &[&format!("{occupied},{doubled}")], None, None, path.to_str().unwrap());
        }
        let result = match fs::read_to_string(&path) {
            Ok(result) => result,
            Err(error) if verify_only && error.kind() == std::io::ErrorKind::NotFound => break,
            Err(error) => panic!("{}: {error}", path.display()),
        };
        let status = result.lines().last().expect("empty attained-seven certificate");
        verify_attained_bound(status, &occupied.to_string(), &doubled.to_string(), 7, anchor);
        attained_branches += field(status, "pairs=");
        last_verified = anchor;
    }
    println!("m=8 first={first} last_verified={last_verified} attained_branches={attained_branches} reduced={reduced} complete={}", last_verified == last);
    last_verified
}

fn verify_attained_refinement(directory: &Path, anchor: usize, masks: (usize, usize)) -> Option<usize> {
    let refined_path = directory.join(format!("anchor-{anchor}-far7-refinement.txt"));
    if !refined_path.exists() {
        return None;
    }
    let initial = fs::read_to_string(directory.join(format!("anchor-{anchor}-far7-residual.txt")))
        .expect("read original attained-seven certificate");
    let refined = fs::read_to_string(refined_path).expect("read attained-seven refinement");
    let terminal = initial.lines().last().expect("empty original certificate");
    let terminal_refined = refined.lines().last().expect("empty refinement");
    let (occupied, doubled) = masks;
    let anchor_prefix = format!("first=Word {{ positive: {occupied}, double: {doubled} }} ");
    assert!(terminal.starts_with(&anchor_prefix));
    assert_eq!(field(terminal, "attained_far="), 7);
    assert!(field(terminal, "maximum=") >= 548);
    verify_attained_bound(terminal_refined, &occupied.to_string(), &doubled.to_string(), 7, anchor);

    let read_branches = |contents: &str, closed| {
        let mut branches = Vec::new();
        for line in contents.lines().take_while(|line| !line.starts_with("first=")) {
            let masks = line.strip_prefix("second=Word { positive: ").expect("second-window masks");
            let (occupied, tail) = masks.split_once(", double: ").expect("doubled mask");
            let (doubled, _) = tail.split_once(" } ").expect("end of masks");
            let bound = field(line, "middle=").max(field(line, "short="));
            assert_eq!(bound < 548, closed);
            branches.push((occupied.parse::<usize>().unwrap(), doubled.parse::<usize>().unwrap()));
        }
        branches.sort_unstable();
        assert!(branches.windows(2).all(|pair| pair[0] != pair[1]));
        branches
    };
    let open = read_branches(&initial, false);
    assert_eq!(open.len(), field(terminal, "survivors="));
    assert_eq!(open.len(), field(terminal_refined, "pairs="));
    assert_eq!(open, read_branches(&refined, true));
    let all_pairs = field(terminal, "pairs=");
    assert!(all_pairs >= open.len());
    println!("m=8 anchor={anchor} attained_branches={all_pairs} refined_branches={} complete=true", open.len());
    Some(all_pairs)
}

fn verify_mass_eight_coverage(directory: &Path) -> bool {
    let mut ranges = Vec::new();
    for (first, last, suffix) in [
        (1, 1000, "ordered-corrected"),
        (1001, 2000, "ordered-corrected"),
        (2001, 3000, "ordered-corrected"),
        (3001, 4000, "ordered-corrected"),
        (4001, 5224, "ordered-corrected"),
        (5226, 5500, "corrected"),
        (5375, 5500, "corrected"),
        (5501, 6000, "corrected"),
        (6001, 7000, "corrected"),
        (7001, 8000, "ordered-corrected"),
        (10001, 12000, "ordered-corrected"),
        (12001, 25743, "ordered-corrected"),
        (20001, 25743, "ordered-corrected"),
    ] {
        let route = directory.join(format!("mass8-route-{first}-{last}-{suffix}"));
        ranges.push((first, verify_route(&route, "8", first, last)));
    }
    for (first, last) in [
        (8001, 8018), (8019, 8250), (8251, 9000), (9001, 10000),
        (12838, 13250), (13251, 20000), (16001, 17000), (17001, 20000),
        (20822, 25743), (22751, 23100), (23101, 24000), (23471, 23530), (23531, 23650),
        (23651, 24000), (23881, 24000), (24001, 24900), (24147, 24152),
        (24153, 24175), (24176, 24200),
        (24201, 24275),
        (24276, 24450), (24451, 24900),
        (24901, 25743),
    ] {
        let route = directory.join(format!("mass8-split-{first}-{last}"));
        ranges.push((first, split_mass_eight(&route, first, last, true)));
    }

    let order = reflection_order(8);
    let total = profile("8").1;
    assert_eq!(order.len(), total);
    for anchor in [5225, 5374] {
        let (occupied, doubled) = order[anchor - 1];
        let cap_six = fs::read_to_string(directory.join(format!("anchor-{anchor}-far-at-most-six.txt")))
            .expect("read individual cap-six certificate");
        let status = cap_six.lines().last().expect("empty cap-six certificate");
        assert!(status.starts_with("m=8 "));
        verify_closed_scan(status, anchor, anchor);
        let attained = fs::read_to_string(directory.join(format!("anchor-{anchor}-attained-seven.txt")))
            .expect("read individual attained-seven certificate");
        verify_attained_bound(attained.lines().last().expect("empty attained-seven certificate"),
                              &occupied.to_string(), &doubled.to_string(), 7, anchor);
        ranges.push((anchor, anchor));
    }
    let refined_anchor = 24146;
    // The split route above checks cap six on its entire interval, including
    // this anchor. The refinement closes precisely its recorded far-seven residuals.
    if verify_attained_refinement(directory, refined_anchor, order[refined_anchor - 1]).is_some() {
        ranges.push((refined_anchor, refined_anchor));
    }

    // Every representative reduction is to a smaller index. The union must
    // supply all those earlier cases before it certifies the mass-eight case.
    ranges.sort_unstable();
    let mut missing = Vec::new();
    let mut cursor = 1;
    for (first, last) in ranges.into_iter().filter(|(first, last)| first <= last) {
        if first > cursor {
            missing.push((cursor, first - 1));
        }
        cursor = cursor.max(last + 1);
    }
    if cursor <= total {
        missing.push((cursor, total));
    }
    let consecutive = missing.first().map_or(total, |&(first, _)| first - 1);
    let uncovered: usize = missing.iter().map(|&(first, last)| last - first + 1).sum();
    println!("m=8 consecutive={consecutive}/{total} uncovered={uncovered} missing={missing:?}");
    missing.is_empty()
}

fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if let [mode, directory] = args.as_slice() {
        if mode == "--verify-records" {
            let directory = Path::new(directory);
            assert!(verify_mass_eight_coverage(directory));
            verify_records::check(directory);
            return;
        }
        if mode == "--verify-eight-coverage" {
            if !verify_mass_eight_coverage(Path::new(directory)) {
                std::process::exit(2);
            }
            return;
        }
    }
    if let [mode, first, last] = args.as_slice() {
        if mode == "--split-eight" {
            split_mass_eight(Path::new("."), first.parse().unwrap(), last.parse().unwrap(), false);
            return;
        }
    }
    if let [mode, directory, first, last] = args.as_slice() {
        if mode == "--verify-split-eight" {
            split_mass_eight(Path::new(directory), first.parse().unwrap(), last.parse().unwrap(), true);
            return;
        }
    }
    if let [verify, directory, mass, first, last] = args.as_slice() {
        if verify == "--verify" {
            verify_route(Path::new(directory), mass, first.parse().unwrap(), last.parse().unwrap());
            return;
        }
    }
    let [first_arg, last_arg, extra @ ..] = args.as_slice() else {
        panic!("expected start, end and optional scanner name, mass and attained-seven solver");
    };
    assert!(extra.len() <= 3);
    let scanner = extra.first().map_or("anchor-first", String::as_str);
    let mass_arg = extra.get(1).map_or("8", String::as_str);
    let attained_seven = extra.get(2).map_or("attained-seven-cover", String::as_str);
    let (label, count, far_mass) = profile(mass_arg);
    let first: usize = first_arg.parse().unwrap();
    let last: usize = last_arg.parse().unwrap();
    assert!(1 <= first && first <= last && last <= count);
    let prefix = format!("mass{mass_arg}-route-{first}-{last}");
    let status_prefix = format!("m={mass_arg} ");
    let mut start = first;
    while start <= last {
        let global_cap = matches!(mass_arg, "9" | "10").then_some(far_mass);
        let scan = run(scanner, &[mass_arg], Some((start, last)), global_cap,
                       &format!("{prefix}-scan-{start}.txt"));
        let status = scan.lines().last().unwrap();
        if status.starts_with(&status_prefix) {
            verify_closed_scan(status, start, last);
            println!("closed interval {start} through {last}");
            break;
        }
        assert!(status.starts_with("first_residual "));
        let index = field(status, "representative=");
        let occupied = field(status, "occupied=").to_string();
        let doubled = field(status, "doubled=").to_string();
        let anchor_far = recorded_far_cap(status, far_mass);
        assert!((start..=last).contains(&index));
        if start < index {
            println!("closed interval {start} through {}", index - 1);
        }
        let masks = format!("{occupied},{doubled}");
        for cap in (6..anchor_far.max(7)).rev() {
            let small = run(scanner, &[mass_arg], Some((index,index)), Some(cap),
                            &format!("{prefix}-anchor-{index}-cap{cap}.txt"));
            let capped = small.lines().last().unwrap();
            let lower_closed = capped.starts_with(&status_prefix);
            if lower_closed {
                verify_closed_scan(capped, index, index);
            } else {
                assert!(capped.starts_with("first_residual "));
                assert_eq!(field(capped, "representative="), index);
                assert!(cap > 6, "anchor {index} still open at far cap six");
            }
            if cap >= anchor_far {
                // The uncapped scan already excluded every larger far mass.
                assert!(lower_closed);
                break;
            }
            let attained_mass = cap + 1;
            let attained_path = format!("{prefix}-anchor-{index}-far{attained_mass}.txt");
            let attained = if attained_mass == 7 {
                run(attained_seven, &[&masks], None, None, &attained_path)
            } else if attained_mass == 8 && matches!(mass_arg, "9" | "10") {
                run("check-mass-nine-attained-eight", &[&occupied, &doubled], None, None, &attained_path)
            } else {
                run("attained-far", &[&masks, &attained_mass.to_string()], None, None, &attained_path)
            };
            let terminal = attained.lines().last().unwrap();
            verify_attained_bound(terminal, &occupied, &doubled, attained_mass, index);
            if lower_closed {
                break;
            }
        }
        println!("closed anchor {index} occupied={occupied} doubled={doubled}");
        start = index + 1;
    }
    println!("complete mass-{label} interval {first} through {last}");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[should_panic(expected = "has split bound 548")]
    fn rejects_bound_at_exclusion_threshold() {
        verify_closed_scan(
            "m=11 anchor_start=1000 anchor_stop=5000 split_survivors=0 split_max=Some(548)",
            1001,
            5000,
        );
    }

    #[test]
    fn checks_both_attained_certificate_formats() {
        verify_attained_bound("first=Word { positive: 15, double: 15 } attained_far=7 pairs=31 maximum=547 survivors=0", "15", "15", 7, 1);
        verify_attained_bound("first=959,0 pairs=6 maximum=547 survivors=0", "959", "0", 8, 4626);
    }

    #[test]
    #[should_panic(expected = "wrong masks for anchor 4626")]
    fn rejects_attained_certificate_for_another_anchor() {
        verify_attained_bound("first=855,80 pairs=1 maximum=532 survivors=0", "959", "0", 8, 4626);
    }
}
