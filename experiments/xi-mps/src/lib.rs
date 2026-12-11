mod comparison;
mod policy;

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList, PyTuple};
use std::time::Instant;

#[pyclass]
struct MpsCandidates {
    values: Py<PyAny>,
    deficits: Py<PyAny>,
    metadata: Py<PyDict>,
    chunks: Vec<[i64; 2]>,
    timings: Vec<f64>,
}

fn values<'py>(py: Python<'py>, intervals: &Bound<'py, PyDict>) -> PyResult<([f64; 3], [f64; 3])> {
    let fraction = py.import("fractions")?.getattr("Fraction")?;
    let mut centers = [0.; 3];
    let mut deficits = [0.; 3];
    for (i, key) in ["x", "y", "beta"].into_iter().enumerate() {
        let row = intervals
            .get_item(key)?
            .ok_or_else(|| PyValueError::new_err("missing rational input"))?;
        let sum = row
            .get_item(0)?
            .call_method1("__add__", (row.get_item(1)?,))?;
        let scale = row.get_item(2)?.call_method1("__mul__", (2,))?;
        let difference = scale.call_method1("__sub__", (&sum,))?;
        centers[i] = fraction
            .call1((sum, &scale))?
            .call_method0("__float__")?
            .extract()?;
        deficits[i] = fraction
            .call1((difference, &scale))?
            .call_method0("__float__")?
            .extract()?;
    }
    Ok((centers, deficits))
}

fn classifications<'py>(
    torch: &Bound<'py, PyModule>,
    m: &Bound<'py, PyAny>,
    bins: &Bound<'py, PyAny>,
) -> PyResult<Vec<Bound<'py, PyAny>>> {
    let index = torch.getattr("int64")?;
    let coords = bins.call_method1("unbind", (1,))?;
    let x = coords.get_item(0)?;
    let y = coords.get_item(1)?;
    let beta = coords.get_item(2)?;
    let b = m
        .call_method1("mul", (m,))?
        .call_method1("add", (m.call_method1("mul", (&y,))?,))?
        .call_method1(
            "sub",
            (x.call_method1("mul", (2,))?.call_method1("mul", (&x,))?,),
        )?;
    let ax = x.call_method0("abs")?;
    let ay = y.call_method0("abs")?;
    let ab = beta.call_method0("abs")?;
    let psd = ax
        .call_method1("le", (m,))?
        .call_method1("logical_and", (ay.call_method1("le", (m,))?,))?
        .call_method1("logical_and", (b.call_method1("ge", (0,))?,))?;
    let strict = ax
        .call_method1("lt", (m,))?
        .call_method1("logical_and", (y.call_method1("lt", (m,))?,))?
        .call_method1("logical_and", (b.call_method1("gt", (0,))?,))?
        .call_method1("logical_and", (&psd,))?;
    let direct = psd
        .call_method1("to", (&index,))?
        .call_method1("add", (strict.call_method1("to", (&index,))?,))?;
    let schur_psd = ax
        .call_method1("le", (m,))?
        .call_method1("logical_and", (ab.call_method1("le", (m,))?,))?;
    let schur_strict = ax
        .call_method1("lt", (m,))?
        .call_method1("logical_and", (ab.call_method1("lt", (m,))?,))?;
    let schur = schur_psd
        .call_method1("to", (&index,))?
        .call_method1("add", (schur_strict.call_method1("to", (&index,))?,))?;
    Ok(vec![
        bins.clone(),
        direct,
        schur,
        torch.call_method1("sign", (b,))?,
    ])
}

#[pymethods]
impl MpsCandidates {
    #[new]
    fn new(py: Python<'_>, intervals: &Bound<'_, PyDict>) -> PyResult<Self> {
        let sys = py.import("sys")?;
        if sys.getattr("modules")?.contains("torch")? {
            return Err(PyValueError::new_err(
                "Torch imported before fallback was disabled",
            ));
        }
        py.import("os")?
            .getattr("environ")?
            .set_item("PYTORCH_ENABLE_MPS_FALLBACK", "0")?;
        let torch = py.import("torch")?;
        let backend = torch.getattr("backends")?.getattr("mps")?;
        if !backend.call_method0("is_built")?.is_truthy()?
            || !backend.call_method0("is_available")?.is_truthy()?
        {
            return Err(PyValueError::new_err("MPS required"));
        }
        let (centers, deficits) = values(py, intervals)?;
        let options = PyDict::new(py);
        options.set_item("device", torch.call_method1("device", ("mps",))?)?;
        options.set_item("dtype", torch.getattr("float32")?)?;
        let values = torch.call_method("tensor", (centers.to_vec(),), Some(&options))?;
        let deficits = torch.call_method("tensor", (deficits.to_vec(),), Some(&options))?;
        torch.getattr("mps")?.call_method0("synchronize")?;
        let metadata = PyDict::new(py);
        metadata.set_item("executed", true)?;
        metadata.set_item("device", values.getattr("device")?.str()?)?;
        metadata.set_item("float_dtype", values.getattr("dtype")?.str()?)?;
        metadata.set_item("integer_dtype", "torch.int64")?;
        metadata.set_item("mps_built", true)?;
        metadata.set_item("mps_available", true)?;
        metadata.set_item("cpu_fallback", "0")?;
        metadata.set_item("coordinates", ["x", "y", "beta"])?;
        metadata.set_item(
            "float32_values",
            values.call_method0("cpu")?.call_method0("tolist")?,
        )?;
        metadata.set_item(
            "float32_deficits",
            deficits.call_method0("cpu")?.call_method0("tolist")?,
        )?;
        metadata.set_item("timing_scope","synchronize before timer and after MPS work; includes allocation and dispatch, excludes CPU transfer")?;
        Ok(Self {
            values: values.unbind(),
            deficits: deficits.unbind(),
            metadata: metadata.unbind(),
            chunks: vec![],
            timings: vec![],
        })
    }

    fn chunk<'py>(
        &mut self,
        py: Python<'py>,
        first: i64,
        last: i64,
    ) -> PyResult<Bound<'py, PyDict>> {
        if !policy::valid_chunk(first, last) {
            return Err(PyValueError::new_err("range/chunk outside [1, 1400000]"));
        }
        let torch = py.import("torch")?;
        let int = torch.getattr("int64")?;
        let kwargs = PyDict::new(py);
        kwargs.set_item("dtype", &int)?;
        kwargs.set_item("device", "mps")?;
        let sync = torch.getattr("mps")?;
        sync.call_method0("synchronize")?;
        let started = Instant::now();
        let m = torch.call_method("arange", (first, last + 1), Some(&kwargs))?;
        let mf = m
            .call_method1("to", (torch.getattr("float32")?,))?
            .call_method1("unsqueeze", (1,))?;
        let naive = mf
            .call_method1("mul", (self.values.bind(py),))?
            .call_method1("add", (0.5,))?
            .call_method0("floor")?
            .call_method1("to", (&int,))?;
        let offset = mf
            .call_method1("mul", (self.deficits.bind(py),))?
            .call_method1("sub", (0.5,))?
            .call_method0("ceil")?
            .call_method1("to", (&int,))?;
        let centered = m
            .call_method1("unsqueeze", (1,))?
            .call_method1("sub", (offset,))?;
        let groups = [
            ("naive", classifications(&torch, &m, &naive)?),
            ("centered", classifications(&torch, &m, &centered)?),
        ];
        sync.call_method0("synchronize")?;
        self.timings.push(started.elapsed().as_secs_f64());
        self.chunks.push([first, last]);
        let metadata = self.metadata.bind(py);
        for (label, t) in [("index", &m), ("sign", &groups[0].1[3])] {
            metadata.set_item(
                format!("actual_{label}_device"),
                t.getattr("device")?.str()?,
            )?;
            metadata.set_item(format!("actual_{label}_dtype"), t.getattr("dtype")?.str()?)?;
        }
        let out = PyDict::new(py);
        for (name, rows) in groups {
            let converted = rows
                .iter()
                .map(|v| v.call_method0("cpu")?.call_method0("tolist"))
                .collect::<PyResult<Vec<_>>>()?;
            out.set_item(name, PyTuple::new(py, converted)?)?;
        }
        Ok(out)
    }

    fn summary<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let result = self.metadata.bind(py).copy()?;
        result.set_item("executed_chunks", PyList::new(py, &self.chunks)?)?;
        result.set_item("synchronized_seconds_per_chunk", &self.timings)?;
        result.set_item(
            "synchronized_seconds_total",
            self.timings.iter().sum::<f64>(),
        )?;
        Ok(result)
    }
}

#[pymodule]
fn _trureturing_xi_mps(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<MpsCandidates>()?;
    module.add_class::<comparison::Comparison>()?;
    Ok(())
}
