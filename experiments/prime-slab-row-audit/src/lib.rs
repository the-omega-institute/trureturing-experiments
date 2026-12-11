mod constants;
mod policy;
use num_bigint::BigUint;
use num_rational::Ratio;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyFloat, PyInt, PyList, PyString};
use serde_json::{Number, json};
use std::str::FromStr;

const PARAMETER_ERROR: &str = "GPU returned parameters disagree with row ID";
const PRIMES: [u32; 8] = [2, 3, 5, 7, 11, 13, 17, 19];

fn product(primes: [u32; 3], exponents: [u32; 3], mask: u8) -> BigUint {
    primes
        .into_iter()
        .zip(exponents)
        .enumerate()
        .map(|(i, (prime, b))| BigUint::from(prime).pow(b + u32::from((mask >> i) & 1)))
        .product()
}

fn integer(number: &BigUint) -> Number {
    Number::from_str(&number.to_string()).expect("arbitrary precision unsigned integer")
}

#[pyfunction]
fn audit_row<'py>(
    py: Python<'py>,
    raw: &Bound<'py, PyAny>,
    constants: &Bound<'py, PyAny>,
) -> PyResult<Bound<'py, PyAny>> {
    let vector = raw.get_item("integers")?;
    if vector.len()? != 18 {
        return Err(PyValueError::new_err("raw integer shape/types"));
    }
    let mut values = [0i64; 18];
    for (slot, item) in values.iter_mut().zip(vector.try_iter()?) {
        let item = item?;
        if !item.get_type().is(&py.get_type::<PyInt>()) {
            return Err(PyValueError::new_err("raw integer shape/types"));
        }
        // Every supported parameter and flag fits i64. All out-of-range integers
        // fail the same field check regardless of their sign or magnitude.
        *slot = item.extract::<i64>().unwrap_or(i64::MIN);
    }
    let id = values[0];
    if !(0..56 * 4096 * 25).contains(&id) {
        return Err(PyValueError::new_err("raw ID outside fixed domain"));
    }
    let box_id = id / 25;
    let slot = id % 25;
    let triple = box_id / 4096;
    let rem = box_id % 4096;
    let b = [rem / 256, rem / 16 % 16, rem % 16];
    let constant = constants.get_item(triple)?;
    let p = constant.get_item("primes")?.extract::<[u32; 3]>()?;
    let masks = constant.get_item("sorted_masks")?.extract::<[u8; 8]>()?;
    if p.iter().any(|prime| !PRIMES.contains(prime)) || masks.iter().any(|m| *m > 7) {
        return Err(PyValueError::new_err("invalid prime or corner mask"));
    }
    let (j, axis) = if slot < 7 {
        (slot + 1, -1)
    } else {
        (1 + (slot - 7) / 3, (slot - 7) % 3)
    };
    let lower = masks[j as usize - 1];
    let upper = masks[j as usize];
    let next = if axis < 0 {
        -1
    } else {
        i64::from(masks[j as usize + 1])
    };
    let [p0, p1, p2] = p.map(i64::from);
    let expected = [
        id,
        box_id,
        slot,
        triple,
        b[0],
        b[1],
        b[2],
        p0,
        p1,
        p2,
        i64::from(lower),
        i64::from(upper),
        next,
        j,
        axis,
    ];
    if values[..15] != expected || !vector.is_instance_of::<PyList>() {
        return Err(PyValueError::new_err(PARAMETER_ERROR));
    }
    let raw_bits = values[15];
    let active_flag = values[16];
    let error = values[17];
    if !(0..=31).contains(&raw_bits)
        || !(0..=1).contains(&active_flag)
        || !(0..=15).contains(&error)
    {
        return Err(PyValueError::new_err("unknown guard/activity/error bits"));
    }
    let fp = raw.get_item("floats")?;
    if fp.len()? != 14 {
        return Err(PyValueError::new_err("raw float shape/types"));
    }
    let strings = fp.try_iter()?.collect::<PyResult<Vec<_>>>()?;
    if strings
        .iter()
        .any(|s| !s.get_type().is(&py.get_type::<PyString>()))
    {
        return Err(PyValueError::new_err("raw float shape/types"));
    }
    let from_hex = py.get_type::<PyFloat>().getattr("fromhex")?;
    let mut floating = [0_f64; 14];
    for (value, string) in floating.iter_mut().zip(strings) {
        *value = from_hex.call1((string,))?.extract()?;
    }
    let exponents = b.map(|v| v as u32);
    let r = product(p, exponents, lower);
    let ru = product(p, exponents, upper);
    let prime_product: u32 = p.iter().product();
    let x = &r * prime_product;
    let c: [BigUint; 3] = std::array::from_fn(|i| BigUint::from(p[i]).pow(exponents[i] + 1));
    let d: [Number; 3] = std::array::from_fn(|i| integer(&(&c[i] * p[i])));
    let cutoff = r > BigUint::from(5040u32);
    let (bits, active, q1, t1, kind) = if axis < 0 {
        (
            u8::from(cutoff),
            cutoff,
            Ratio::from_integer(&ru * prime_product),
            Ratio::from_integer(ru),
            "adjacent",
        )
    } else {
        let i = axis as usize;
        let e = BigUint::from(p[i]).pow(3 * (2 * exponents[i] + 3));
        let multiplier = &x * prime_product;
        let following = product(p, exponents, next as u8);
        let bits = policy::reflection_bits(
            cutoff,
            c[i].pow(3) < x,
            &x * &x < e,
            &multiplier * &ru < e,
            e < &multiplier * following,
        );
        let t1 = Ratio::new(e.clone(), multiplier);
        if t1.is_integer() {
            return Err(PyValueError::new_err(
                "reflected exp(T1) must be nonintegral",
            ));
        }
        (bits, bits == 31, Ratio::new(e, x.clone()), t1, "reflected")
    };
    let mut disagreements = Vec::new();
    if i64::from(bits) != raw_bits {
        disagreements.push("guard_bits");
    }
    if (active_flag != 0) != active {
        disagreements.push("activity");
    }
    if error & 1 != 0 {
        disagreements.push("integer_error");
    }
    let proposal = policy::proposal(
        active_flag != 0,
        error as u8,
        floating.iter().all(|v| v.is_finite()),
        floating[6] + floating[7] < 0.0,
        floating[6] - floating[7] > 0.0,
    );
    let proposed = ["inactive", "indeterminate", "negative", "positive"][usize::from(proposal)];
    let result = json!({
        "row_id": id, "kind":kind, "C":c.each_ref().map(integer), "D":d, "q0":x.to_string(),
        "q1":q1.to_string(), "exp_T1":t1.to_string(), "R_lower":integer(&r),
        "guard_bits":bits,"active":active,"proposed":proposed,
        "disagreements":disagreements,"gpu_error_bits":error
    });
    py.import("json")?
        .call_method1("loads", (result.to_string(),))
}

#[pyfunction]
fn validate_input(data: &[u8]) -> PyResult<()> {
    let doc = serde_json::from_slice(data).map_err(|e| PyValueError::new_err(e.to_string()))?;
    constants::validate(&doc).map_err(PyValueError::new_err)
}

#[pymodule]
fn _trureturing_prime_slab_row_audit(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(validate_input, module)?)?;
    module.add_function(wrap_pyfunction!(audit_row, module)?)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn every_reflection_guard_contributes_its_bit() {
        for mask in 0..32 {
            let has = |bit: u8| (mask & (1u8 << bit)) != 0;
            assert_eq!(
                policy::reflection_bits(has(0), has(1), has(2), has(3), has(4)),
                mask
            );
        }
    }
    #[test]
    fn gpu_error_overrides_signed_finite_values() {
        assert_eq!(policy::proposal(true, 4, true, true, false), 1);
        assert_eq!(policy::proposal(true, 0, false, false, true), 1);
        assert_eq!(policy::proposal(true, 0, true, false, true), 3);
        assert_eq!(policy::proposal(false, 4, true, true, false), 0);
    }
}
