mod policy;
use pyo3::prelude::*;
use pyo3::types::PyDict;
use std::ffi::CString;

const BRIDGE: &str = include_str!("../bridge.py");

fn install(module: &Bound<'_, PyModule>, role: &str) -> PyResult<()> {
    let py = module.py();
    let scope = PyDict::new(py);
    scope.set_item("role", role)?;
    scope.set_item("module", module)?;
    py.run(&CString::new(BRIDGE)?, Some(&scope), None)
}

#[pymodule]
fn _trureturing_xi_arb(module: &Bound<'_, PyModule>) -> PyResult<()> {
    install(module, "arb")
}

#[pymodule]
fn _trureturing_xi_mps(module: &Bound<'_, PyModule>) -> PyResult<()> {
    install(module, "mps")
}

#[pymodule]
fn _trureturing_xi_publication(module: &Bound<'_, PyModule>) -> PyResult<()> {
    install(module, "publication")
}

#[pyfunction]
fn exit_status(complete: bool, recording_failure: bool) -> u8 {
    policy::status(complete, recording_failure)
}

#[pymodule]
fn _trureturing_xi_experiment(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(exit_status, module)?)?;
    Ok(())
}
