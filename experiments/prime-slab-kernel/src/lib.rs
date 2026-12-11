mod policy;

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyBytes;

const SHADER: &str = include_str!("search.metal");

#[pyfunction]
fn kernel_sha256(py: Python<'_>) -> PyResult<String> {
    py.import("hashlib")?
        .call_method1("sha256", (PyBytes::new(py, SHADER.as_bytes()),))?
        .call_method0("hexdigest")?
        .extract()
}

#[pyfunction]
fn compile_kernel(py: Python<'_>) -> PyResult<Py<PyAny>> {
    let fallback = py
        .import("os")?
        .getattr("environ")?
        .call_method1("get", ("PYTORCH_ENABLE_MPS_FALLBACK",))?;
    if fallback.extract::<Option<String>>()?.as_deref() != Some("0") {
        return Err(PyValueError::new_err(
            "disable MPS fallback before loading Torch",
        ));
    }
    let torch = py.import("torch")?;
    if torch.getattr("__version__")?.extract::<String>()? != "2.8.0" {
        return Err(PyValueError::new_err("torch pin mismatch"));
    }
    let mps = torch.getattr("backends")?.getattr("mps")?;
    if !mps.call_method0("is_built")?.is_truthy()?
        || !mps.call_method0("is_available")?.is_truthy()?
    {
        return Err(PyValueError::new_err(
            "actual MPS device unavailable; CPU fallback prohibited",
        ));
    }
    Ok(torch
        .getattr("mps")?
        .call_method1("compile_shader", (SHADER,))?
        .unbind())
}

#[pyfunction]
fn dispatch_window(first: i64, last: i64) -> PyResult<(i32, i32)> {
    policy::dispatch_window(first, last)
        .ok_or_else(|| PyValueError::new_err("box window outside the registered prime-slab domain"))
}

#[pymodule]
fn _trureturing_prime_slab_kernel(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(kernel_sha256, module)?)?;
    module.add_function(wrap_pyfunction!(compile_kernel, module)?)?;
    module.add_function(wrap_pyfunction!(dispatch_window, module)?)?;
    Ok(())
}
