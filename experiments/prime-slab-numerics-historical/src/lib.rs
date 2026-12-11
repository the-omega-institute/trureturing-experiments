use pyo3::exceptions::PyRuntimeError;
use pyo3::prelude::*;
use pyo3::types::PyDict;
use std::ffi::CString;

#[pymodule]
fn _trureturing_prime_slab_numerics(module: &Bound<'_, PyModule>) -> PyResult<()> {
    let py = module.py();
    let scope = PyDict::new(py);
    let source = CString::new(include_str!("../author.py"))?;
    py.run(&source, Some(&scope), None)?;
    let evaluate = scope
        .get_item("evaluate")?
        .ok_or_else(|| PyRuntimeError::new_err("historical evaluator missing"))?;
    module.add("evaluate", evaluate)
}
