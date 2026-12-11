mod atomic;
mod policy;
use pyo3::exceptions::{PyKeyError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;
use std::path::{Path, PathBuf};

fn field<'py>(o: &Bound<'py, PyDict>, key: &str) -> PyResult<Bound<'py, PyAny>> {
    o.get_item(key)?
        .ok_or_else(|| PyKeyError::new_err(key.to_owned()))
}

fn json_bytes(report: &Bound<'_, PyDict>) -> PyResult<Vec<u8>> {
    let py = report.py();
    let opts = PyDict::new(py);
    opts.set_item("sort_keys", true)?;
    opts.set_item("indent", 2)?;
    opts.set_item("allow_nan", false)?;
    let mut text: String = py
        .import("json")?
        .call_method("dumps", (report,), Some(&opts))?
        .extract()?;
    text.push('\n');
    Ok(text.into_bytes())
}

fn render(report: &Bound<'_, PyDict>) -> PyResult<Vec<u8>> {
    let py = report.py();
    let json = py.import("json")?;
    let opts = PyDict::new(py);
    opts.set_item("sort_keys", true)?;
    opts.set_item("allow_nan", false)?;
    let mut lines = Vec::with_capacity(report.len());
    for (k, v) in report.iter() {
        let name: String = json.call_method1("dumps", (k,))?.extract()?;
        let value: String = json.call_method("dumps", (v,), Some(&opts))?.extract()?;
        lines.push(format!("  {name}: {value}"));
    }
    Ok(format!(
        "{}{{\n{}\n}}\n```\n",
        include_str!("report-header.md"),
        lines.join(",\n")
    )
    .into_bytes())
}

fn resolve(py: Python<'_>, p: &Path) -> PyResult<PathBuf> {
    py.import("pathlib")?
        .getattr("Path")?
        .call1((p,))?
        .call_method0("resolve")?
        .extract()
}

#[pyfunction]
fn publish(report: &Bound<'_, PyDict>, root: PathBuf, destination: PathBuf) -> PyResult<()> {
    let py = report.py();
    let coverage = field(report, "coverage")?;
    let unconfirmed = field(report, "status")?.extract::<String>()? == "publication_unconfirmed";
    let complete = field(report, "mathematical_status")?.extract::<String>()? == "complete";
    if !policy::publishable(
        unconfirmed,
        complete,
        coverage.get_item("unresolved_count")?.extract()?,
    ) {
        return Err(PyValueError::new_err(
            "incomplete runs cannot publish/replace a report",
        ));
    }
    let path = resolve(py, &destination)?;
    let root = resolve(py, &root)?;
    let parent = path
        .parent()
        .ok_or_else(|| PyValueError::new_err("report path must have a parent"))?;
    if parent.starts_with(&root) {
        let interval = coverage
            .get_item("requested_interval")?
            .extract::<Vec<i64>>()?;
        let executed = field(report, "mps")?.get_item("executed")?.is_truthy()?;
        if !policy::repository_report(
            true,
            parent.starts_with(root.join("docs/reports")),
            interval == [1, 1_399_999],
            executed,
        ) {
            return Err(PyValueError::new_err(
                "repository reports require a full actual MPS prefix",
            ));
        }
    }
    std::fs::create_dir_all(parent)?;
    atomic::persist(&path, &render(report)?)?;
    Ok(())
}

fn message(py: Python<'_>, error: PyErr) -> PyResult<String> {
    let prefix = error.get_type(py).name()?.extract::<String>()?;
    Ok(format!("{prefix}: {}", error.value(py).str()?))
}

#[pyfunction]
fn finish(
    report: &Bound<'_, PyDict>,
    runtime: PathBuf,
    root: PathBuf,
    destination: PathBuf,
) -> PyResult<()> {
    let py = report.py();
    let complete = field(report, "mathematical_status")?.extract::<String>()? == "complete";
    if complete {
        report.set_item("status", "publication_unconfirmed")?;
    }
    let write_record = || -> PyResult<()> {
        atomic::persist(&runtime, &json_bytes(report)?)?;
        Ok(())
    };
    let outcome = (|| -> PyResult<()> {
        write_record()?;
        if complete {
            match publish(report, root, destination) {
                Ok(()) => report.set_item("status", "complete")?,
                Err(err) => {
                    report.set_item("status", "publication_failed")?;
                    report.set_item("error", message(py, err)?)?;
                }
            }
            write_record()?;
        }
        Ok(())
    })();
    if let Err(err) = outcome {
        report.set_item("runtime_record_error", message(py, err)?)?;
        if !policy::record_state(
            field(report, "status")?.extract::<String>()? == "publication_failed",
        ) {
            report.set_item("status", "recording_failed")?;
        }
    }
    Ok(())
}

#[pymodule]
fn _trureturing_xi_publication(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(publish, module)?)?;
    module.add_function(wrap_pyfunction!(finish, module)?)?;
    Ok(())
}
