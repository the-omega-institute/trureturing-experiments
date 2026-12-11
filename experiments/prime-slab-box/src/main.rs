mod policy;

use num_bigint::BigUint;
use num_rational::Ratio;
use serde_json::{Number, Value, json};
use sha2::{Digest, Sha256};
use std::error::Error;
use std::io::{self, BufRead, BufWriter, Write};
use std::process::ExitCode;
use std::str::FromStr;

type Result<T> = std::result::Result<T, Box<dyn Error>>;
const DEFINITION: &str = "actual-prime-closed-slab-dual-minus-hermite-sum-variance-v1";

fn number(n: &BigUint) -> Number {
    Number::from_str(&n.to_string()).expect("unsigned decimal integer")
}

struct Corner {
    mask: usize,
    exponents: [u32; 3],
    product: u128,
}

fn make_box(mut pairs: [[u32; 2]; 3]) -> Result<Value> {
    pairs.sort_unstable();
    let primes = pairs.map(|pair| pair[0]);
    let exponents = pairs.map(|pair| pair[1]);
    if primes[0] != 2
        || primes[1] != 3
        || ![23, 29, 31].contains(&primes[2])
        || exponents.iter().any(|e| *e > 15)
    {
        return Err(
            "expected the registered primes (2,3,q), q=23,29,31, and exponents 0..15".into(),
        );
    }
    let p: u128 = primes.iter().map(|p| u128::from(*p)).product();
    let c: [u128; 3] = std::array::from_fn(|i| u128::from(primes[i]).pow(exponents[i] + 1));
    let d: [u128; 3] = std::array::from_fn(|i| c[i] * u128::from(primes[i]));
    let mut corners = Vec::with_capacity(8);
    for mask in 0..8 {
        let powers: [u32; 3] = std::array::from_fn(|i| exponents[i] + ((mask >> i) & 1) as u32);
        let product = primes
            .iter()
            .zip(powers)
            .map(|(prime, power)| u128::from(*prime).pow(power))
            .product();
        corners.push(Corner {
            mask,
            exponents: powers,
            product,
        });
    }
    corners.sort_unstable_by_key(|corner| corner.product);
    let encoded: Vec<_> = corners
        .iter()
        .map(|c| json!({"mask":c.mask,"exponents":c.exponents,"product":c.product}))
        .collect();
    let mut slots = Vec::with_capacity(25);
    let mut nodes = Vec::new();
    for slot in 0..25 {
        let (j, axis) = if slot < 7 {
            (slot + 1, None)
        } else {
            (1 + (slot - 7) / 3, Some((slot - 7) % 3))
        };
        let lower = &corners[j - 1];
        let upper = &corners[j];
        let r = lower.product;
        let x = BigUint::from(p) * r;
        let passing = policy::cutoff(r);
        let kind = if axis.is_some() {
            "reflection"
        } else {
            "adjacent"
        };
        let origin = json!({"slot":slot,"kind":kind,"j":j,"i":axis});
        let mut guards = json!({"R_lower":r,"cutoff":5040});
        let (bits, active, q1) = if let Some(i) = axis {
            let e = BigUint::from(primes[i]).pow(3 * (2 * exponents[i] + 3));
            let cube = BigUint::from(c[i]).pow(3);
            let square = &x * &x;
            let factor = BigUint::from(p) * p * r;
            let middle = &factor * upper.product;
            let following = &factor * corners[j + 1].product;
            let bits =
                policy::reflection_mask(passing, cube < x, square < e, middle < e, e < following);
            for (field, value) in [
                ("cube", &cube),
                ("X", &x),
                ("X_squared", &square),
                ("E", &e),
                ("middle", &middle),
                ("upper", &following),
            ] {
                guards[field] = Value::Number(number(value));
            }
            (bits, bits == 31, Ratio::new(e, x.clone()))
        } else {
            (
                u8::from(passing),
                passing,
                Ratio::from_integer(BigUint::from(p) * upper.product),
            )
        };
        let mut entry = origin.clone();
        entry["guard_bits"] = json!(bits);
        entry["active"] = json!(active);
        entry["key"] = Value::Null;
        if active {
            let input = json!({"definition":DEFINITION,"coordinates":pairs,"exp_M0":x.to_string(),"exp_M1":q1.to_string()});
            let key = format!("{:x}", Sha256::digest(serde_json::to_vec(&input)?));
            let t1 = Ratio::new(q1.numer().clone(), q1.denom() * p);
            let exact = json!({"C":c,"D":d,"exp_T0":r.to_string(),"exp_T1":t1.to_string(),
                               "two_configurations":[lower.exponents,upper.exponents],"guards":guards});
            nodes.push(json!({"key":key,"input":input,"exact":exact,"origin":origin}));
            entry["key"] = Value::String(key);
        }
        slots.push(entry);
    }
    Ok(json!({"coordinates":pairs,"corners":encoded,"slots":slots,"nodes":nodes}))
}

fn run() -> Result<()> {
    let options: Vec<String> = std::env::args().skip(1).collect();
    match options.as_slice() {
        [] => {}
        [flag] if flag == "--protocol" => {
            println!("request-response-v1");
            return Ok(());
        }
        [flag] if flag == "--version" => {
            println!("{} {}", env!("CARGO_PKG_NAME"), env!("CARGO_PKG_VERSION"));
            return Ok(());
        }
        [flag] if flag == "--help" || flag == "-h" => {
            println!(
                "Read one registered coordinate box per JSON line and immediately write its result."
            );
            return Ok(());
        }
        _ => return Err("unknown argument; use --help".into()),
    }
    let mut out = BufWriter::new(io::stdout().lock());
    for line in io::stdin().lock().lines() {
        let pairs: [[u32; 2]; 3] = serde_json::from_str(&line?)?;
        let output = make_box(pairs)?;
        serde_json::to_writer(&mut out, &output)?;
        writeln!(out)?;
        out.flush()?;
    }
    Ok(())
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("prime slab box error: {e}");
            ExitCode::from(2)
        }
    }
}
