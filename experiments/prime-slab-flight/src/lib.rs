mod policy;

use policy::Stop;
use pyo3::prelude::*;

fn is_pilot(limits: &Bound<'_, PyAny>) -> PyResult<bool> {
    limits.getattr("phase")?.eq("pilot")
}

fn spent(limits: &Bound<'_, PyAny>, pilot: bool) -> PyResult<u64> {
    if pilot {
        limits
            .getattr("store")?
            .call_method1("spent_ns", ("pilot",))?
            .extract()
    } else {
        Ok(0)
    }
}

#[pyfunction]
fn remaining_ns(limits: &Bound<'_, PyAny>, clock: &Bound<'_, PyAny>) -> PyResult<u128> {
    let deadline = limits.getattr("deadline")?.extract::<f64>()?;
    let current = clock.call0()?.extract::<f64>()?;
    let wall = ((deadline - current) * 1e9) as u128;
    let pilot = is_pilot(limits)?;
    let cost = spent(limits, pilot)?;
    // A signal received while reading the clock or SQLite is visible here.
    let interrupted = limits.getattr("requested")?.is_truthy()?;
    Ok(policy::allowance(pilot, wall, cost, interrupted))
}

#[pyfunction]
fn reason(
    limits: &Bound<'_, PyAny>,
    clock: &Bound<'_, PyAny>,
    disk_usage: &Bound<'_, PyAny>,
) -> PyResult<Option<String>> {
    let requested = limits.getattr("requested")?;
    if policy::decide(requested.is_truthy()?, false, false, 0, u64::MAX) == Stop::Signal {
        return Ok(Some(requested.extract()?));
    }
    let current = clock.call0()?.extract::<f64>()?;
    let deadline = limits.getattr("deadline")?.extract::<f64>()?;
    if policy::decide(false, current >= deadline, false, 0, u64::MAX) == Stop::Clock {
        return Ok(Some("flight-clock".into()));
    }
    let pilot = is_pilot(limits)?;
    let cost = spent(limits, pilot)?;
    if policy::decide(false, false, pilot, cost, u64::MAX) == Stop::Pilot {
        return Ok(Some("pilot-evaluation-cap".into()));
    }
    let usage = disk_usage.call1((limits.getattr("output")?,))?;
    let free_bytes = usage.getattr("free")?.extract()?;
    Ok(
        (policy::decide(false, false, pilot, cost, free_bytes) == Stop::Disk)
            .then(|| "low-free-space".into()),
    )
}

#[pymodule]
fn _trureturing_prime_slab_flight(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(remaining_ns, module)?)?;
    module.add_function(wrap_pyfunction!(reason, module)?)?;
    Ok(())
}
