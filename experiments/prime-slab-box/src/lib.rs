mod box_grid;
mod policy;
use box_grid::make_box;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

/// Generate a single exact box inside the foreground Python operator.
#[pyfunction]
fn box_json(pairs: [[u32; 2]; 3]) -> PyResult<String> {
    let value = make_box(pairs).map_err(|err| PyValueError::new_err(err.to_string()))?;
    serde_json::to_string(&value).map_err(|err| PyValueError::new_err(err.to_string()))
}

#[pymodule]
fn _trureturing_prime_slab_box(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(box_json, module)?)?;
    Ok(())
}
