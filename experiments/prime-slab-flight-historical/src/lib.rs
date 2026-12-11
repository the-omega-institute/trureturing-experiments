use pyo3::prelude::*;
use pyo3::types::PyDict;
use std::ffi::CString;

#[pymodule]
fn _trureturing_prime_slab_flight(module: &Bound<'_, PyModule>) -> PyResult<()> {
    let py = module.py();
    let scope = PyDict::new(py);
    let historical = CString::new(include_str!("../historical.py"))?;
    let adapter = CString::new(include_str!("../bridge.py"))?;
    py.run(&historical, Some(&scope), None)?;
    py.run(&adapter, Some(&scope), None)?;
    module.add("reason", scope.get_item("reason")?.unwrap())?;
    module.add("remaining_ns", scope.get_item("remaining_ns")?.unwrap())?;
    Ok(())
}
