// Scan one interval and replace exactly one residual anchor at a time by
// the complete attained-far-seven / far-at-most-six partition.
use std::fs;
use std::process::Command;

fn run(program: &str, args: &[&str], interval: Option<(usize, usize)>, output: &str) -> String {
    let mut command = Command::new(format!("./{program}"));
    command.args(args);
    if let Some((first, last)) = interval {
        command.env("WAIST717_ANCHOR_START", (first - 1).to_string())
            .env("WAIST717_ANCHOR_LIMIT", last.to_string());
    }
    let result = command.output().unwrap();
    fs::write(output, &result.stdout).unwrap();
    if !result.status.success() {
        eprint!("{}", String::from_utf8_lossy(&result.stderr));
        panic!("{program} failed at {output}");
    }
    String::from_utf8(result.stdout).unwrap()
}

fn field(line: &str, key: &str) -> usize {
    line.split_whitespace().find_map(|entry| entry.strip_prefix(key))
        .expect("required output field").parse().unwrap()
}

fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let [first_arg, last_arg] = args.as_slice() else { panic!("expected start and end"); };
    let first: usize = first_arg.parse().unwrap();
    let last: usize = last_arg.parse().unwrap();
    assert!(1 <= first && first <= last && last <= 13876);
    let mut start = first;
    while start <= last {
        let scan = run("rank717-first-residual", &["8"], Some((start, last)),
                       &format!("mass8-route-{first}-{last}-scan-{start}.txt"));
        let status = scan.lines().last().unwrap();
        if status.starts_with("m=8 ") {
            assert_eq!(field(status, "anchor_start="), start - 1);
            assert_eq!(field(status, "anchor_stop="), last);
            assert_eq!(field(status, "split_survivors="), 0);
            println!("closed interval {start} through {last}");
            break;
        }
        assert!(status.starts_with("first_residual "));
        let index = field(status, "representative=");
        let occupied = field(status, "occupied=").to_string();
        let doubled = field(status, "doubled=").to_string();
        assert!((start..=last).contains(&index));
        if start < index {
            println!("closed interval {start} through {}", index - 1);
        }
        let small = run("rank717-anchor-cap6-mass8", &["8"], Some((index,index)),
                        &format!("mass8-route-{first}-{last}-anchor-{index}-cap6.txt"));
        let cap6 = small.lines().last().unwrap();
        assert_eq!(field(cap6, "anchor_start="), index - 1);
        assert_eq!(field(cap6, "anchor_stop="), index);
        if field(cap6, "split_survivors=") != 0 {
            panic!("anchor {index} still open at far cap six");
        }
        let far7_path = format!("mass8-route-{first}-{last}-anchor-{index}-far7.txt");
        let far7 = run("close717-two-twelve-windows", &[&occupied,&doubled,"7"], None, &far7_path);
        let seven = far7.lines().last().unwrap();
        let maximum = field(seven,"maximum=");
        if maximum >= 540 {
            let refined = run("two-twelve-covered", &[&occupied,&doubled,&far7_path], None,
                              &format!("mass8-route-{first}-{last}-anchor-{index}-refined.txt"));
            let result = refined.lines().last().unwrap();
            assert_eq!(field(result, "remaining="), 0, "anchor {index} still open");
            assert!(field(result, "maximum=") < 540);
        }
        println!("closed anchor {index} occupied={occupied} doubled={doubled}");
        start = index + 1;
    }
    println!("complete mass-eight interval {first} through {last}");
}
