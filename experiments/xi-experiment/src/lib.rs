mod policy;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};
use std::path::{Path, PathBuf};
use std::time::Instant;

struct Process<'py> {
    subprocess: Bound<'py, PyModule>,
    args: Vec<String>,
    input: String,
}
impl<'py> Process<'py> {
    fn new(
        py: Python<'py>,
        binary: &Path,
        first: i64,
        last: i64,
        input: &Bound<'py, PyAny>,
    ) -> PyResult<Self> {
        let args = vec![
            binary
                .to_str()
                .ok_or_else(|| PyValueError::new_err("invalid grid path"))?
                .to_owned(),
            "--first".into(),
            first.to_string(),
            "--last".into(),
            last.to_string(),
        ];
        let input = py
            .import("json")?
            .call_method1("dumps", (input,))?
            .extract()?;
        Ok(Self {
            subprocess: py.import("subprocess")?,
            args,
            input,
        })
    }
    fn evidence(mut self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        self.args.push("--evidence".into());
        let opts = PyDict::new(py);
        opts.set_item("input", &self.input)?;
        opts.set_item("text", true)?;
        let output = self
            .subprocess
            .call_method("check_output", (self.args,), Some(&opts))?;
        Ok(py
            .import("json")?
            .call_method1("loads", (output,))?
            .cast_into()?)
    }
    fn rows(self, py: Python<'py>) -> PyResult<String> {
        let opts = PyDict::new(py);
        opts.set_item("input", self.input)?;
        opts.set_item("text", true)?;
        self.subprocess
            .call_method("check_output", (self.args,), Some(&opts))?
            .extract()
    }
}
const CLASSES: [&str; 3] = ["indefinite", "singular", "pd"];
fn value<'py>(obj: &Bound<'py, PyDict>, name: &str) -> PyResult<Bound<'py, PyAny>> {
    obj.get_item(name)?
        .ok_or_else(|| PyValueError::new_err(format!("missing {name}")))
}

fn compare_chunk(
    processed: &mut i64,
    rows: &str,
    first: i64,
    last: i64,
    candidates: &Bound<'_, PyAny>,
    totals: &Bound<'_, PyDict>,
) -> PyResult<()> {
    let mut next = first;
    for line in rows.lines() {
        let fields: Vec<_> = line.split(',').collect();
        if next > last || fields.first().and_then(|s| s.parse::<i64>().ok()) != Some(next) {
            return Err(PyValueError::new_err(
                "grid reader skipped or reordered a resolution",
            ));
        }
        let offset = (next - first) as usize;
        if fields.as_slice().get(1..) != Some(&["unresolved"][..]) {
            if fields.len() != 6 {
                return Err(PyValueError::new_err("invalid exact grid row"));
            }
            let bins = fields[1..4]
                .iter()
                .map(|s| {
                    s.parse::<i64>()
                        .map_err(|_| PyValueError::new_err("invalid exact grid row"))
                })
                .collect::<PyResult<Vec<_>>>()?;
            for name in ["naive", "centered"] {
                let group = candidates.get_item(name)?;
                let values = (
                    group.get_item(0)?.get_item(offset)?,
                    group.get_item(1)?.get_item(offset)?,
                    group.get_item(2)?.get_item(offset)?,
                    group.get_item(3)?.get_item(offset)?,
                );
                value(totals, name)?
                    .call_method1("record", (next, &bins, fields[4], fields[5], values))?;
            }
        }
        *processed = next;
        next += 1;
    }
    if next != last + 1 {
        return Err(PyValueError::new_err("incomplete exact grid chunk"));
    }
    Ok(())
}

#[pyfunction]
#[pyo3(signature=(report,settings,arb,metal,publication,grid,root,runtime,destination))]
fn execute(
    py: Python<'_>,
    report: &Bound<'_, PyDict>,
    settings: &Bound<'_, PyDict>,
    arb: &Bound<'_, PyModule>,
    metal: &Bound<'_, PyAny>,
    publication: &Bound<'_, PyModule>,
    grid: PathBuf,
    root: PathBuf,
    runtime: PathBuf,
    destination: PathBuf,
) -> PyResult<i32> {
    let number = |name: &str| -> PyResult<i64> { value(settings, name)?.extract() };
    let (first, last, chunk, precision, digits) = (
        number("first")?,
        number("last")?,
        number("chunk")?,
        number("precision")?,
        number("digits")?,
    );
    if !policy::supported(first, last, chunk, precision, digits) {
        return Err(PyValueError::new_err("unsupported experiment settings"));
    }
    let expected = last - first + 1;
    let coverage = PyDict::new(py);
    coverage.set_item("requested_interval", [first, last])?;
    coverage.set_item("expected_count", expected)?;
    coverage.set_item("classified_count", 0)?;
    coverage.set_item("attempted_count", 0)?;
    coverage.set_item("completed_intervals", PyList::empty(py))?;
    coverage.set_item("unresolved_ranges", [[first, last]])?;
    coverage.set_item("unresolved_count", expected)?;
    report.set_item("coverage", coverage)?;
    let counts = PyDict::new(py);
    for method in ["entrywise", "schur"] {
        let cc = PyDict::new(py);
        for name in CLASSES {
            cc.set_item(name, 0)?;
        }
        counts.set_item(method, cc)?;
    }
    report.set_item("exact_counts", counts)?;
    report.set_item(
        "classification_sha256",
        "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
    )?;
    report.set_item("schur_reconstruction_identity_checked_count", 0)?;
    report.set_item("digest_complete_for_requested_interval", false)?;
    report.set_item("all_positive_integer_resolutions_classified", false)?;
    report.set_item("gpu_comparisons", py.None())?;
    let result = (|| -> PyResult<()> {
        let inputs = arb.call_method1("certify", (precision, digits))?;
        let intervals = inputs.get_item(0)?;
        let receipt = inputs.get_item(1)?;
        report.set_item("rational_intervals_a_b_d", &intervals)?;
        report.set_item("input_certification", &receipt)?;
        let state = PyDict::new(py);
        state.set_item("intervals", &intervals)?;
        state.set_item("coarse", receipt.get_item("coarse_intervals")?)?;
        let start = Instant::now();
        let evidence = Process::new(py, &grid, first, last, &state)?.evidence(py)?;
        report.set_item("tail", value(&evidence, "tail")?)?;
        let gpu = if value(settings, "mode")?.extract::<String>()? == "mps" {
            Some(metal.getattr("MpsCandidates")?.call1((&intervals,))?)
        } else {
            None
        };
        if let Some(gpu) = gpu {
            let totals = PyDict::new(py);
            for name in ["naive", "centered"] {
                totals.set_item(name, metal.getattr("Comparison")?.call0()?)?;
            }
            let mut processed = first - 1;
            let enumeration = (|| -> PyResult<()> {
                for lower in (first..=last).step_by(chunk as usize) {
                    let upper = last.min(lower + chunk - 1);
                    let values = gpu.call_method1("chunk", (lower, upper))?;
                    let rows = Process::new(py, &grid, lower, upper, &intervals)?.rows(py)?;
                    compare_chunk(&mut processed, &rows, lower, upper, &values, &totals)?;
                }
                Ok(())
            })();
            let summaries = PyDict::new(py);
            for (key, accumulator) in totals.iter() {
                let summary = accumulator.call_method0("summary")?;
                summaries.set_item(key, summary)?;
            }
            report.set_item("gpu_comparisons", &summaries)?;
            report.set_item("mps", gpu.call_method0("summary")?)?;
            if let Err(error) = enumeration {
                if processed >= first {
                    let prefix = Process::new(py, &grid, first, processed, &state)?.evidence(py)?;
                    let cov = value(&prefix, "coverage")?;
                    let mut holes: Vec<[i64; 2]> = cov.get_item("unresolved_ranges")?.extract()?;
                    if processed < last {
                        if let Some(end) = holes.last_mut().filter(|r| r[1] == processed) {
                            end[1] = last;
                        } else {
                            holes.push([processed + 1, last]);
                        }
                    }
                    cov.set_item("requested_interval", [first, last])?;
                    cov.set_item("expected_count", expected)?;
                    cov.set_item("unresolved_ranges", holes)?;
                    cov.set_item(
                        "unresolved_count",
                        expected - cov.get_item("classified_count")?.extract::<i64>()?,
                    )?;
                    for key in [
                        "coverage",
                        "exact_counts",
                        "classification_sha256",
                        "schur_reconstruction_identity_checked_count",
                    ] {
                        report.set_item(key, value(&prefix, key)?)?;
                    }
                }
                return Err(error);
            }
            for sum in summaries.values() {
                if !sum
                    .get_item("compared_count")?
                    .eq(value(&evidence, "coverage")?.get_item("classified_count")?)?
                {
                    return Err(PyValueError::new_err("GPU comparison coverage"));
                }
            }
            for (key, val) in evidence.iter() {
                report.set_item(key, val)?;
            }
            let controls = value(report, "controls")?;
            for m in [200, 1_400_000] {
                let data = gpu.call_method1("chunk", (m, m))?;
                let result = PyDict::new(py);
                for name in ["naive", "centered"] {
                    let group = data.get_item(name)?;
                    let row = PyDict::new(py);
                    row.set_item("bins", group.get_item(0)?.get_item(0)?)?;
                    for (idx, key) in [(1, "entrywise"), (2, "schur")] {
                        let index = group.get_item(idx)?.get_item(0)?.extract::<usize>()?;
                        row.set_item(
                            key,
                            CLASSES
                                .get(index)
                                .ok_or_else(|| PyValueError::new_err("bad candidate class"))?,
                        )?;
                    }
                    row.set_item("b_sign", group.get_item(3)?.get_item(0)?)?;
                    result.set_item(name, row)?;
                }
                controls.get_item(m.to_string())?.set_item("mps", result)?;
            }
            report.set_item("mps", gpu.call_method0("summary")?)?;
        } else {
            for (key, val) in evidence.iter() {
                report.set_item(key, val)?;
            }
        }
        report.set_item("enumeration_seconds", start.elapsed().as_secs_f64())?;
        report.set_item(
            "status",
            if value(report, "coverage")?
                .get_item("unresolved_count")?
                .extract::<i64>()?
                == 0
            {
                "complete"
            } else {
                "incomplete"
            },
        )?;
        Ok(())
    })();
    if let Err(error) = result {
        report.set_item("digest_complete_for_requested_interval", false)?;
        report.set_item("all_positive_integer_resolutions_classified", false)?;
        report.set_item(
            "error",
            format!("{}: {}", error.get_type(py).name()?, error.value(py).str()?),
        )?;
    }
    let dt = py.import("datetime")?;
    let now = dt
        .getattr("datetime")?
        .call_method1("now", (dt.getattr("timezone")?.getattr("utc")?,))?
        .call_method0("isoformat")?;
    report.set_item("finished_at_utc", now)?;
    report.set_item("mathematical_status", value(report, "status")?)?;
    publication.call_method1("finish", (report, runtime, root, destination))?;
    Ok(
        if policy::passed(
            value(report, "status")?.extract::<String>()? == "complete",
            report.contains("runtime_record_error")?,
        ) {
            0
        } else {
            1
        },
    )
}
#[pymodule]
fn _trureturing_xi_experiment(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(execute, module)?)?;
    Ok(())
}
