use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use serde_json::{Value, json};

const CLASSES: [&str; 3] = ["indefinite", "singular", "pd"];
const COORDINATES: [&str; 3] = ["x", "y", "beta"];
#[pyclass]
#[derive(Default)]
pub struct Comparison {
    count: u64,
    mismatched: u64,
    coordinates: [u64; 3],
    entry_bins: u64,
    signs: u64,
    direct_errors: u64,
    schur_errors: u64,
    direct_counts: [u64; 3],
    schur_counts: [u64; 3],
    confusion: [[u64; 3]; 3],
    examples: Vec<Value>,
    sign_examples: Vec<Value>,
    last: Option<Value>,
}
fn class(name: &str) -> PyResult<usize> {
    CLASSES
        .iter()
        .position(|&c| c == name)
        .ok_or_else(|| PyValueError::new_err("unknown exact class"))
}
fn by_key(keys: [&str; 3], values: [u64; 3]) -> Value {
    Value::Object(
        keys.into_iter()
            .zip(values)
            .map(|(k, v)| (k.to_string(), v.into()))
            .collect(),
    )
}

#[pymethods]
impl Comparison {
    #[new]
    fn new() -> Self {
        Self::default()
    }

    fn record(
        &mut self,
        m: i64,
        bins: [i64; 3],
        direct: &str,
        schur: &str,
        candidate: ([i64; 3], usize, usize, i8),
    ) -> PyResult<()> {
        let (returned, cd, cs, sign) = candidate;
        let ed = class(direct)?;
        let es = class(schur)?;
        if !crate::policy::valid_chunk(m, m)
            || bins.iter().any(|&x| x < -m || x > m)
            || cd >= 3
            || cs >= 3
            || !(-1..=1).contains(&sign)
        {
            return Err(PyValueError::new_err("invalid candidate comparison"));
        }
        let exact_sign = (m * m + m * bins[1] - 2 * bins[0] * bins[0]).signum() as i8;
        let diff = [
            bins[0] != returned[0],
            bins[1] != returned[1],
            bins[2] != returned[2],
        ];
        self.count += 1;
        self.mismatched += u64::from(diff.iter().any(|b| *b));
        self.entry_bins += u64::from(diff[0] || diff[1]);
        for (i, d) in diff.iter().enumerate() {
            self.coordinates[i] += u64::from(*d);
        }
        self.signs += u64::from(exact_sign != sign);
        self.direct_errors += u64::from(ed != cd);
        self.schur_errors += u64::from(es != cs);
        self.direct_counts[cd] += 1;
        self.schur_counts[cs] += 1;
        self.confusion[ed][cd] += 1;
        if crate::policy::mismatch(
            diff[0],
            diff[1],
            diff[2],
            exact_sign != sign,
            ed != cd,
            es != cs,
        ) {
            let sample = json!({"m":m,"exact_bins":bins,"candidate_bins":returned,"exact_entrywise":direct,"candidate_entrywise":CLASSES[cd],
                "exact_schur":schur,"candidate_schur":CLASSES[cs],"exact_b_sign":exact_sign,"candidate_b_sign":sign});
            if crate::policy::keep_example(self.examples.len() as u8, 6) {
                self.examples.push(sample.clone());
            }
            if exact_sign != sign && crate::policy::keep_example(self.sign_examples.len() as u8, 3)
            {
                self.sign_examples.push(sample.clone());
            }
            self.last = Some(sample);
        }
        Ok(())
    }

    fn summary<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let confusion = Value::Object(
            CLASSES
                .into_iter()
                .zip(self.confusion)
                .map(|(k, v)| (k.to_string(), by_key(CLASSES, v)))
                .collect(),
        );
        let mut summary = json!({"compared_count":self.count,"bin_mismatch_resolutions":self.mismatched,
            "bin_mismatches_by_coordinate":by_key(COORDINATES,self.coordinates),"entrywise_bin_mismatch_resolutions":self.entry_bins,
            "b_sign_mismatches":self.signs,"entrywise_class_mismatches":self.direct_errors,"schur_class_mismatches":self.schur_errors,
            "entrywise_counts":by_key(CLASSES,self.direct_counts),"schur_counts":by_key(CLASSES,self.schur_counts),
            "entrywise_confusion_exact_then_candidate":confusion,"examples":self.examples,"sign_examples":self.sign_examples});
        if let Some(last) = &self.last {
            summary["last_example"] = last.clone();
        }
        py.import("json")?
            .call_method1("loads", (summary.to_string(),))
    }
}
