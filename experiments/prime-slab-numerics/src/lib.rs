mod policy;

use policy::Weight;
use pyo3::exceptions::{PyArithmeticError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};

type Number<'py> = Bound<'py, PyAny>;
const ORDERS: [[usize; 3]; 6] = [
    [0, 1, 2],
    [0, 2, 1],
    [1, 0, 2],
    [1, 2, 0],
    [2, 0, 1],
    [2, 1, 0],
];

struct Arithmetic<'py> {
    fraction: Number<'py>,
    arb: Number<'py>,
    one: Number<'py>,
    zero: Number<'py>,
}

impl<'py> Arithmetic<'py> {
    fn logq(&self, value: &Number<'py>) -> PyResult<Number<'py>> {
        let rational = self.fraction.call1((value,))?;
        let top = self.arb.call1((rational.getattr("numerator")?,))?;
        let bottom = self.arb.call1((rational.getattr("denominator")?,))?;
        top.div(bottom)?.call_method0("log")
    }

    fn outside_ratio(
        &self,
        q0: &Number<'py>,
        q1: &Number<'py>,
        z: &Number<'py>,
    ) -> PyResult<Number<'py>> {
        let cube = self.fraction.call1((z,))?.pow(3, z.py().None())?;
        if cube.lt(q0)? {
            q0.div(cube)
        } else if cube.gt(q1)? {
            cube.div(q1)
        } else {
            self.fraction.call1((1,))
        }
    }
}

fn support<'py>(x: &Number<'py>) -> PyResult<Number<'py>> {
    x.neg()?.call_method0("exp")?.neg()?.call_method0("log1p")
}

fn domain_error() -> PyErr {
    PyValueError::new_err("outside positive feasible-mixture domain")
}

#[allow(non_snake_case)]
#[pyfunction]
fn evaluate<'py>(
    py: Python<'py>,
    C: &Number<'py>,
    D: &Number<'py>,
    q0: &Number<'py>,
    q1: &Number<'py>,
) -> PyResult<Bound<'py, PyDict>> {
    let ops = Arithmetic {
        fraction: py.import("fractions")?.getattr("Fraction")?,
        arb: py.import("flint")?.getattr("arb")?,
        one: 1_i32_i32.into_pyobject(py)?.into_any(),
        zero: 0_i32_i32.into_pyobject(py)?.into_any(),
    };
    let q0 = ops.fraction.call1((q0,))?;
    let q1 = ops.fraction.call1((q1,))?;
    let ordered = q0.gt(0)? && q0.le(&q1)?;
    if !ordered || C.len()? != 3 || D.len()? != 3 {
        return Err(domain_error());
    }
    let cs = [C.get_item(0)?, C.get_item(1)?, C.get_item(2)?];
    let ds = [D.get_item(0)?, D.get_item(1)?, D.get_item(2)?];
    let mut product = ops.one.clone();
    for (c, d) in cs.iter().zip(&ds) {
        if !c.gt(1)? || !c.lt(d)? {
            return Err(domain_error());
        }
        product = product.mul(c)?;
    }
    if !policy::feasible(ordered, true, true, q1.ge(&product)?) {
        return Err(domain_error());
    }

    let mut fc = Vec::new();
    let mut fd = Vec::new();
    let mut steps = Vec::new();
    let mut heights = Vec::new();
    let mut distance_ratios = Vec::new();
    let mut nearest_ties = Vec::new();
    let mut v = ops.zero.clone();
    let mut least = &cs[0];
    for (i, (c, d)) in cs.iter().zip(&ds).enumerate() {
        if c.lt(least)? {
            least = c;
        }
        let step = ops.fraction.call1((d, c))?;
        heights.push(ops.logq(&step)?);
        steps.push(step);
        fc.push(support(&ops.logq(c)?)?);
        fd.push(support(&ops.logq(d)?)?);
        let rc = ops.outside_ratio(&q0, &q1, c)?;
        let rd = ops.outside_ratio(&q0, &q1, d)?;
        let tied = rc.eq(&rd)?;
        if tied {
            nearest_ties.push(i);
        }
        let ratio = if policy::nearer(rc.lt(&rd)?, tied) {
            rc
        } else {
            rd
        };
        distance_ratios.push(ratio.str()?);
        let delta = ops.logq(&ratio)?.div(3)?;
        v = v.add(delta.mul(&delta)?)?;
    }
    let rho = v.div(6)?.call_method0("sqrt")?;
    let mu = ops.logq(&q1)?.div(3)?;
    let ell = ops.logq(least)?;
    let lower = mu.sub(&rho)?;
    let two = 2_i32.into_pyobject(py)?.into_any();
    let upper = mu.add(two.mul(&rho)?)?;
    if !(lower.gt(0)? && upper.gt(0)?) {
        return Err(PyArithmeticError::new_err(
            "positive envelope support not enclosed at this precision",
        ));
    }
    let initial_budget = q1.div(ops.fraction.call1((product,))?)?;
    let mut mixtures = Vec::new();
    let weights = PyList::empty(py);
    for order in ORDERS {
        let mut budget = initial_budget.clone();
        let mut y = [ops.zero.clone(), ops.zero.clone(), ops.zero.clone()];
        for i in order {
            y[i] = match policy::clip(budget.le(1)?, budget.ge(&steps[i])?) {
                Weight::Zero => ops.arb.call1((0,))?,
                Weight::One => ops.arb.call1((1,))?,
                Weight::Fractional => ops.logq(&budget)?.div(&heights[i])?,
            };
            budget = budget.div(&steps[i])?;
        }
        let mut sum = ops.zero.clone();
        for i in 0..3 {
            let left = ops.one.sub(&y[i])?.mul(&fc[i])?;
            sum = sum.add(left.add(y[i].mul(&fd[i])?)?)?;
        }
        weights.append(PyList::new(py, y.into_iter())?)?;
        mixtures.push(sum);
    }
    let mut dual = mixtures[0].clone();
    for mixture in &mixtures[1..] {
        dual = dual.call_method1("max", (mixture,))?;
    }
    let psi = support(&upper)?.add(two.mul(support(&lower)?)?)?;
    let out = PyDict::new(py);
    out.set_item("G", dual.sub(&psi)?)?;
    out.set_item("D", dual)?;
    out.set_item("Psi", psi)?;
    out.set_item("rho", rho)?;
    out.set_item("V0", v)?;
    out.set_item("L", lower)?;
    out.set_item("H", upper)?;
    out.set_item("ell", ell)?;
    out.set_item("M0", ops.logq(&q0)?)?;
    out.set_item("M1", ops.logq(&q1)?)?;
    out.set_item("mixtures", PyList::new(py, mixtures)?)?;
    out.set_item("weights", weights)?;
    out.set_item("nearest_ties", nearest_ties)?;
    out.set_item("distance_ratios", PyList::new(py, distance_ratios)?)?;
    Ok(out)
}

#[pymodule]
fn _trureturing_prime_slab_numerics(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(evaluate, module)?)?;
    Ok(())
}
