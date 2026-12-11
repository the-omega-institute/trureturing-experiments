use crate::{CLASSES, Grid, Interval, Result, classes};
use num_bigint::BigInt;
use num_rational::{BigRational, Ratio};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};

const LIMIT: i64 = 1_400_000;
type Fraction = Ratio<i128>;

fn entrywise(m: i64, kx: i64, ky: i64) -> Result<Value> {
    let class = classes(m, kx, ky, 0)[0];
    let (m, kx, ky) = (i128::from(m), i128::from(kx), i128::from(ky));
    let b = m * m + m * ky - 2 * kx * kx;
    let determinant = Fraction::new((m - ky) * b, m.pow(3));
    let mut witness = json!({"m":m,"kx":kx,"ky":ky,"b":b,"class":CLASSES[class as usize],"determinant":determinant.to_string()});
    if b < 0 || class == 1 {
        let (vector, scale) = if b <= 0 {
            ([m, -2 * kx, m], m)
        } else {
            ([1, 0, -1], 1)
        };
        let [a, c, e] = vector;
        let value = Fraction::new(
            (a * a + c * c + e * e) * m + 2 * kx * (a * c + c * e) + 2 * ky * a * e,
            m,
        );
        if !crate::policy::witness_sign(b, value.is_integer(), value.to_integer()) {
            return Err("invalid exact witness".into());
        }
        witness["vector"] = json!(vector);
        witness["quadratic_value"] = json!(value.to_integer());
        witness["normalized_vector"] = json!(vector.map(|v| {
            let r = Fraction::new(v, scale);
            if r.is_integer() {
                json!(r.to_integer())
            } else {
                json!(r.to_string())
            }
        }));
        witness["normalized_quadratic_value"] =
            json!((value / Fraction::from_integer(scale * scale)).to_string());
    }
    Ok(witness)
}

fn schur(m: i64, kx: i64, kb: i64) -> Result<Value> {
    let class = classes(m, kx, 0, kb)[1];
    let (m, kx, kb) = (i128::from(m), i128::from(kx), i128::from(kb));
    let square = m * m - kx * kx;
    let y = Fraction::new(m * kx * kx + square * kb, m.pow(3));
    let det = Fraction::new(square * square * (m * m - kb * kb), m.pow(6));
    let mut witness = json!({"m":m,"kx":kx,"kb":kb,"y_reconstructed":y.to_string(),"determinant":det.to_string(),"class":CLASSES[class as usize]});
    if *det.numer() == 0 {
        let one = Fraction::from_integer(1);
        let zero = Fraction::from_integer(0);
        let x = Fraction::new(kx, m);
        let vector = if kx.abs() == m {
            [one, -x, zero]
        } else if kb == m {
            [one, zero, -one]
        } else {
            [one, -x * 2, one]
        };
        let [a, c, e] = vector;
        if a * a + c * c + e * e + x * (a * c + c * e) * 2 + y * a * e * 2 != zero {
            return Err("Schur null witness".into());
        }
        witness["null_vector"] = json!(vector.map(|v| v.to_string()));
        witness["quadratic_value"] = json!("0");
    }
    Ok(witness)
}

// For the admitted domain every factor and each sixth-degree product fits i128.
fn schur_identity(m: i64, kx: i64, kb: i64) -> bool {
    let (m, kx, kb) = (i128::from(m), i128::from(kx), i128::from(kb));
    let square = m * m - kx * kx;
    let y = m * kx * kx + square * kb;
    let cube = m.pow(3);
    (cube - y) * (cube + y - 2 * m * kx * kx) == square * square * (m * m - kb * kb)
}

fn endpoints(value: &Interval) -> [BigRational; 2] {
    [&value.low, &value.high].map(|n| BigRational::new(n.clone(), value.denominator.clone()))
}

fn tail(grid: &Grid, coarse: &Value) -> Result<Value> {
    let ratio = |a: i64, b: i64| BigRational::new(BigInt::from(a), BigInt::from(b));
    let one = ratio(1, 1);
    let gap = endpoints(&Interval::read(coarse, "gap")?)[0].clone();
    let step = ratio(1, 2 * LIMIT);
    let error = ratio(5, 2 * LIMIT) + ratio(1, 2 * LIMIT * LIMIT);
    let remaining = &gap - &error;
    let [xl, xh] = endpoints(&grid.0[0]);
    let [yl, yh] = endpoints(&grid.0[1]);
    let [bl, bh] = endpoints(&grid.0[2]);
    let (xlow, xhigh, yhigh, blow, bhigh) = (
        &xl - &step,
        &xh + &step,
        &yh + &step,
        &bl - &step,
        &bh + &step,
    );
    if remaining <= ratio(0, 1) || xlow <= -&one || xhigh >= one || yhigh >= one {
        return Err("tail bounds failed".into());
    }
    if blow <= -&one || bhigh >= one {
        return Err("Schur tail strictness failed".into());
    }
    if yl - ratio(2, 1) * &xh * &xh + &one <= ratio(0, 1) {
        return Err("independent endpoint PD check failed".into());
    }
    Ok(
        json!({"status":"paper inequality plus exact rational endpoint arithmetic; not Lean-frozen","from_m":LIMIT,
        "gap_lower_used":gap.to_string(),"error_at_M":error.to_string(),"gap_minus_error":remaining.to_string(),
        "rounded_x_lower":xlow.to_string(),"rounded_x_upper":xhigh.to_string(),"rounded_y_upper":yhigh.to_string(),"rounded_beta_lower":blow.to_string(),"rounded_beta_upper":bhigh.to_string(),
        "schur_consequence":"Schur rounded fixed matrix is PD for every integer m>=1400000",
        "proof":"g'=gap+dy-4*x*dx-2*dx^2 >= gap-5/(2m)-1/(2m^2); error decreases for m>=M; -1<x'<1 and y'<1 separately certified",
        "consequence":"entrywise rounded fixed matrix is PD for every integer m>=1400000"}),
    )
}

fn add_range(ranges: &mut Vec<[i64; 2]>, m: i64) {
    if let Some([_, last]) = ranges.last_mut()
        && *last + 1 == m
    {
        *last = m;
    } else {
        ranges.push([m, m]);
    }
}

pub fn report(grid: &Grid, input: &Value, first: i64, last: i64) -> Result<Value> {
    let bound = tail(grid, &input["coarse"])?;
    let mut digest = Sha256::new();
    let mut counts = [[0i64; 3]; 2];
    let mut extremes = [[None::<[[i64; 3]; 2]>; 3]; 2];
    let (mut complete, mut holes) = (Vec::new(), Vec::new());
    for m in first..=last {
        let Some([kx, ky, kb]) = grid.bins(m) else {
            add_range(&mut holes, m);
            continue;
        };
        let [direct, sch] = classes(m, kx, ky, kb);
        if !schur_identity(m, kx, kb) {
            return Err("per-resolution Schur reconstruction".into());
        }
        digest.update(format!(
            "{m},{kx},{ky},{kb},{},{}\n",
            CLASSES[direct as usize], CLASSES[sch as usize]
        ));
        for (method, index, pair) in [(0, direct, ky), (1, sch, kb)] {
            let class = index as usize;
            counts[method][class] += 1;
            let row = [m, kx, pair];
            extremes[method][class].get_or_insert([row, row])[1] = row;
        }
        add_range(&mut complete, m);
    }
    let mut controls = json!({});
    for m in [200, LIMIT] {
        let bins = grid.bins(m).ok_or("control bins unresolved")?;
        let [kx, ky, kb] = bins;
        controls[m.to_string()] =
            json!({"certified_bins":bins,"entrywise":entrywise(m,kx,ky)?,"schur":schur(m,kx,kb)?});
    }
    let mut witnesses = json!({"entrywise":{},"schur":{}});
    let mut totals = json!({"entrywise":{},"schur":{}});
    for (i, method) in ["entrywise", "schur"].iter().enumerate() {
        for (j, class) in CLASSES.iter().enumerate() {
            totals[method][class] = json!(counts[i][j]);
            if let Some(rows) = extremes[i][j] {
                for (label, [m, kx, k]) in ["first", "last"].into_iter().zip(rows) {
                    witnesses[method][class][label] = if i == 0 {
                        entrywise(m, kx, k)?
                    } else {
                        schur(m, kx, k)?
                    };
                }
            }
        }
    }
    let expected = last - first + 1;
    let classified: i64 = counts[0].iter().sum();
    let coverage = json!({"requested_interval":[first,last],"expected_count":expected,"classified_count":classified,"attempted_count":expected,
        "completed_intervals":complete,"unresolved_ranges":holes,"unresolved_count":expected-classified});
    Ok(
        json!({"coverage":coverage,"exact_counts":totals,"controls":controls,"tail":bound,"witnesses":witnesses,
        "classification_sha256":format!("{:x}",digest.finalize()),"schur_reconstruction_identity_checked_count":classified,
        "digest_complete_for_requested_interval":crate::policy::coverage_complete(first,last,classified),
        "all_positive_integer_resolutions_classified":classified==expected && first==1 && last==LIMIT-1}),
    )
}
