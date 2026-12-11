mod policy;

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList, PyTuple};

type Ball<'py> = Bound<'py, PyAny>;

// Calling the pinned Python-FLINT numerical primitives retains FLINT's interval and
// power-series rounding. The experiment's formula and certification policy live here.
fn coefficients<'py>(flint: &Bound<'py, PyModule>) -> PyResult<Vec<(&'static str, Ball<'py>)>> {
    let arb = flint.getattr("arb")?;
    let t = flint.getattr("arb_series")?.call1((vec![0, 1],))?;
    let s = t.call_method1("__radd__", (1,))?;
    let half_s = s.call_method1("__truediv__", (2,))?;
    let log_pi = arb.call_method0("pi")?.call_method0("log")?;
    let exponent = s
        .call_method0("__neg__")?
        .call_method1("__mul__", (log_pi,))?
        .call_method1("__truediv__", (2,))?;
    let options = PyDict::new(flint.py());
    options.set_item("deflate", true)?;
    let deflated = s.call_method("zeta", (), Some(&options))?;
    let factor = t
        .call_method1("__mul__", (deflated,))?
        .call_method1("__radd__", (1,))?;
    let xi = s
        .call_method1("__mul__", (exponent.call_method0("exp")?,))?
        .call_method1("__mul__", (half_s.call_method0("gamma")?,))?
        .call_method1("__mul__", (factor,))?
        .call_method1("__truediv__", (2,))?;
    let zero = xi.get_item(0)?;
    let f = xi
        .call_method1("__truediv__", (&zero,))?
        .call_method0("log")?;
    let first = f.get_item(1)?;
    let second = f.get_item(2)?;
    let half = arb.call1((1,))?.call_method1("__truediv__", (2,))?;
    if !zero.call_method1("contains", (half,))?.is_truthy()? || !first.gt(0)? {
        return Err(PyValueError::new_err(
            "xi normalization/denominator uncertified",
        ));
    }
    let x = second.call_method1("__truediv__", (&first,))?;
    let y = second
        .call_method1("__rmul__", (2,))?
        .call_method1("__add__", (f.get_item(3)?.call_method1("__rmul__", (3,))?,))?
        .call_method1("__truediv__", (first.call_method1("__rmul__", (2,))?,))?;
    let two_x_squared = x
        .call_method1("__rmul__", (2,))?
        .call_method1("__mul__", (&x,))?;
    let gap = y.call_method1("__sub__", (two_x_squared.call_method1("__sub__", (1,))?,))?;
    let squared = x.call_method1("__mul__", (&x,))?;
    let beta = y
        .call_method1("__sub__", (&squared,))?
        .call_method1("__truediv__", (squared.call_method1("__rsub__", (1,))?,))?;
    Ok(vec![("x", x), ("y", y), ("gap", gap), ("beta", beta)])
}

fn enclose<'py>(
    arb: &Ball<'py>,
    value: &Ball<'py>,
    denominator: &Ball<'py>,
) -> PyResult<Bound<'py, PyTuple>> {
    let floor = value
        .call_method1("__mul__", (denominator,))?
        .call_method0("floor")?
        .call_method0("unique_fmpz")?;
    if floor.is_none() {
        return Err(PyValueError::new_err(
            "scaled Arb floor is not uniquely certified",
        ));
    }
    let low = floor.call_method0("__int__")?;
    let high = low.call_method1("__add__", (1,))?;
    let lower = arb
        .call1((&low,))?
        .call_method1("__truediv__", (denominator,))?;
    let upper = arb
        .call1((&high,))?
        .call_method1("__truediv__", (denominator,))?;
    if !policy::enclosed(!floor.is_none(), lower.lt(value)?, value.lt(&upper)?) {
        return Err(PyValueError::new_err(
            "Arb does not strictly certify both rational endpoints",
        ));
    }
    PyTuple::new(value.py(), [low, high, denominator.clone()])
}

#[pyfunction]
fn certify<'py>(
    py: Python<'py>,
    mut precision: u32,
    digits: u32,
) -> PyResult<(Bound<'py, PyDict>, Bound<'py, PyDict>)> {
    if !(128..=2048).contains(&precision) || !(18..=100).contains(&digits) {
        return Err(PyValueError::new_err("unsupported precision/digits"));
    }
    let flint = py.import("flint")?;
    let arb = flint.getattr("arb")?;
    let ctx = flint.getattr("ctx")?;
    let ten = 10u32.into_pyobject(py)?;
    let scale = ten.call_method1("__pow__", (digits,))?;
    let coarse_scale = ten.call_method1("__pow__", (18,))?;
    let attempts = PyList::empty(py);
    loop {
        ctx.setattr("prec", precision)?;
        ctx.setattr("cap", 4)?;
        let values = coefficients(&flint)?;
        let intervals = PyDict::new(py);
        let coarse = PyDict::new(py);
        let checked = (|| -> PyResult<()> {
            for (name, value) in &values {
                intervals.set_item(name, enclose(&arb, value, &scale)?)?;
            }
            for (name, value) in &values[..3] {
                coarse.set_item(name, enclose(&arb, value, &coarse_scale)?)?;
            }
            let x = &values[0].1;
            let y = &values[1].1;
            let gap = &values[2].1;
            let beta = &values[3].1;
            if !(x.gt(0)?
                && x.lt(1)?
                && y.gt(0)?
                && y.lt(1)?
                && gap.gt(0)?
                && beta.gt(-1)?
                && beta.lt(1)?)
            {
                return Err(PyValueError::new_err("input PD uncertified"));
            }
            Ok(())
        })();
        match checked {
            Ok(()) => {
                let receipt = PyDict::new(py);
                receipt.set_item("precision_bits", precision)?;
                receipt.set_item("series_cap", 4)?;
                receipt.set_item("decimal_digits", digits)?;
                receipt.set_item("refinements", &attempts)?;
                receipt.set_item("coarse_intervals", coarse)?;
                receipt.set_item("method", "unique_fmpz(floor(Arb ball * d)); strict Arb comparisons a/d < ball < (a+1)/d; no decimal display parsed")?;
                receipt.set_item("deflated_zeta", "zeta(s)-1/(s-1)")?;
                receipt.set_item("original_matrix_pd", true)?;
                return Ok((intervals, receipt));
            }
            Err(error) if error.is_instance_of::<PyValueError>(py) => {
                let attempt = PyDict::new(py);
                attempt.set_item("precision_bits", precision)?;
                attempt.set_item("reason", error.value(py).str()?)?;
                attempts.append(attempt)?;
                precision = policy::refine(precision).ok_or_else(|| {
                    PyValueError::new_err("input certification exhausted 2048 bits")
                })?;
            }
            Err(error) => return Err(error),
        }
    }
}

#[pymodule]
fn _trureturing_xi_arb(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(certify, module)?)?;
    Ok(())
}
