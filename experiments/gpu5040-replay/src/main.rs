mod policy;

use nalgebra::DMatrix;
use serde::Deserialize;
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::env;
use std::fs;
use std::process::ExitCode;
use std::time::Instant;

const WORDS: u32 = 65_536;
const LEGAL_WORDS: usize = 840;

#[derive(Deserialize)]
struct Certificate {
    candidate_sha256: String,
    dimension: usize,
    model: Model,
    tensors: Tensors,
    verification: Verification,
}

#[derive(Deserialize)]
struct Model {
    occupation: Vec<usize>,
}

#[derive(Deserialize)]
struct Tensors {
    dtype: String,
    digest_byte_order: String,
    matrices_shape: Vec<usize>,
    initial_shape: Vec<usize>,
    matrices: Vec<Vec<Vec<f32>>>,
    initial: Vec<f32>,
}

#[derive(Deserialize)]
struct Verification {
    result: VerificationSettings,
}

#[derive(Deserialize)]
struct VerificationSettings {
    chunk_size: usize,
}

struct Candidate {
    matrices: Vec<DMatrix<f64>>,
    initial: Vec<f64>,
    chunk_size: usize,
}

fn decode(record: Certificate) -> Result<Candidate, String> {
    let dimension = record.dimension;
    let tensors = record.tensors;
    let chunk_size = record.verification.result.chunk_size;
    if record.model.occupation != [4, 2, 1, 1] {
        return Err("expected occupation (4,2,1,1)".into());
    }
    if !(1..=4096).contains(&chunk_size) {
        return Err("verification chunk size must be in [1, 4096]".into());
    }
    if tensors.dtype != "float32" || tensors.digest_byte_order != "little" {
        return Err("expected the recorded little-endian float32 tensors".into());
    }
    if dimension == 0
        || tensors.initial_shape != [dimension]
        || tensors.initial.len() != dimension
        || tensors.matrices_shape != [4, dimension, dimension]
        || tensors.matrices.len() != 4
        || !tensors.matrices.iter().all(|matrix| {
            matrix.len() == dimension && matrix.iter().all(|row| row.len() == dimension)
        })
    {
        return Err("invalid candidate tensor shapes".into());
    }
    let mut digest = Sha256::new();
    digest.update(format!("torch.float32(4, {dimension}, {dimension})"));
    let mut matrices = Vec::with_capacity(4);
    for input in tensors.matrices {
        let mut values = Vec::with_capacity(dimension * dimension);
        for x in input.into_iter().flatten() {
            if !x.is_finite() {
                return Err("candidate contains nonfinite values".into());
            }
            digest.update(x.to_le_bytes());
            values.push(f64::from(x));
        }
        matrices.push(DMatrix::from_row_slice(dimension, dimension, &values));
    }
    digest.update(format!("torch.float32({dimension},)"));
    for &x in &tensors.initial {
        if !x.is_finite() {
            return Err("candidate contains nonfinite values".into());
        }
        digest.update(x.to_le_bytes());
    }
    if format!("{:x}", digest.finalize()) != record.candidate_sha256 {
        return Err("candidate SHA-256 does not match the stored float32 tensors".into());
    }
    Ok(Candidate {
        matrices,
        initial: tensors.initial.into_iter().map(f64::from).collect(),
        chunk_size,
    })
}

fn word_digits(mut word: u32) -> ([usize; 8], bool) {
    let mut digits = [0; 8];
    let mut counts = [0_u8; 4];
    for digit in digits.iter_mut().rev() {
        let label = policy::last_label(word) as usize;
        *digit = label;
        counts[label] += 1;
        word /= 4;
    }
    (
        digits,
        policy::has_target_occupation(counts[0], counts[1], counts[2], counts[3]),
    )
}

// Adjacent words share a prefix. Keep the exact propagated vector at each depth.
// Each leaf still emits one memory vector and enters the same two full passes.
fn visit_words(candidate: &Candidate, mut visit: impl FnMut(&DMatrix<f64>, &[bool])) {
    let dimension = candidate.initial.len();
    let mut prefixes = vec![vec![0.0; dimension]; 9];
    prefixes[0].copy_from_slice(&candidate.initial);
    let mut previous = [4; 8];
    for start in (0..WORDS).step_by(candidate.chunk_size) {
        let size = candidate.chunk_size.min((WORDS - start) as usize);
        let mut block = DMatrix::zeros(dimension, size);
        let mut legal = Vec::with_capacity(size);
        for column in 0..size {
            let (digits, is_legal) = word_digits(start + column as u32);
            let first_change = digits
                .iter()
                .zip(previous)
                .position(|(a, b)| *a != b)
                .unwrap();
            for depth in first_change..8 {
                let (before, after) = prefixes.split_at_mut(depth + 1);
                let state = &before[depth];
                let next = &mut after[0];
                next.fill(0.0);
                let matrix = &candidate.matrices[digits[depth]];
                for (col, &weight) in state.iter().enumerate() {
                    for (dest, &entry) in next.iter_mut().zip(matrix.column(col).iter()) {
                        *dest += entry * weight;
                    }
                }
            }
            block
                .column_mut(column)
                .as_mut_slice()
                .copy_from_slice(&prefixes[8]);
            legal.push(is_legal);
            previous = digits;
        }
        visit(&block, &legal);
    }
}

fn measure(candidate: &Candidate) -> Result<Value, String> {
    let start = Instant::now();
    let dimension = candidate.initial.len();
    let mut norm_squared = 0.0;
    let mut forbidden = 0.0;
    let mut legal_count = 0;
    let mut target = vec![0.0; dimension];
    let mut density = DMatrix::zeros(dimension, dimension);
    visit_words(candidate, |states, legal| {
        density.gemm(1.0, states, &states.transpose(), 1.0);
        for (state, &is_legal) in states.column_iter().zip(legal) {
            let squared = state.norm_squared();
            norm_squared += squared;
            if is_legal {
                legal_count += 1;
                for (total, value) in target.iter_mut().zip(state.iter()) {
                    *total += value;
                }
            } else {
                forbidden += squared;
            }
        }
    });
    if legal_count != LEGAL_WORDS {
        return Err("full enumeration legal-word count mismatch".into());
    }
    let scale = (legal_count as f64).sqrt();
    for v in &mut target {
        *v /= scale;
    }
    let fidelity: f64 = target.iter().map(|v| v * v).sum();
    let mut residual_squared = 0.0;
    visit_words(candidate, |states, legal| {
        for (state, &is_legal) in states.column_iter().zip(legal) {
            for (value, overlap) in state.iter().zip(&target) {
                let diff = if is_legal {
                    value - overlap / scale
                } else {
                    *value
                };
                residual_squared += diff * diff;
            }
        }
    });
    if !norm_squared.is_finite()
        || !residual_squared.is_finite()
        || !density.iter().all(|value| value.is_finite())
    {
        return Err("nonfinite numerical result".into());
    }
    let eigen = nalgebra::linalg::SymmetricEigen::try_new(
        density,
        f64::EPSILON,
        dimension.saturating_mul(100),
    )
    .ok_or("memory-density eigensolver did not converge")?;
    let largest = eigen.eigenvalues.max();
    let mut gram = -DMatrix::<f64>::identity(dimension, dimension);
    for matrix in &candidate.matrices {
        gram += matrix.transpose() * matrix;
    }
    let initial_norm = candidate.initial.iter().map(|v| v * v).sum::<f64>().sqrt();
    let result = json!({
        "method":"independent Rust CPU float64 full enumeration, two chunked passes",
        "candidate_modified":false, "dimension":dimension, "occupation":[4,2,1,1],
        "full_words":WORDS, "legal_words":legal_count, "chunk_size":candidate.chunk_size,
        "norm":norm_squared.sqrt(),"norm_squared":norm_squared, "initial_norm":initial_norm,
        "gram_max_abs_error":gram.amax(), "target_fidelity":fidelity, "forbidden_leakage_squared":forbidden,
        "target_separated_memory_residual_l2":residual_squared.sqrt(), "target_separated_memory_residual_squared":residual_squared,
        "best_product_memory_residual_l2":(norm_squared-largest).max(0.0).sqrt(),"largest_memory_density_eigenvalue":largest,
        "target_overlap_vector":target, "seconds":start.elapsed().as_secs_f64(),
        "interpretation":"finite precision evidence, not success, closure, or a lower bound"
    });
    if result.as_object().unwrap().values().any(Value::is_null) {
        return Err("nonfinite numerical result".into());
    }
    Ok(result)
}

fn run() -> Result<(), String> {
    let args: Vec<_> = env::args_os().skip(1).collect();
    let [path] = args.as_slice() else {
        return Err("usage: trureturing-gpu5040-replay RESULT_JSON".into());
    };
    let bytes = fs::read(path).map_err(|err| err.to_string())?;
    let record: Certificate = serde_json::from_slice(&bytes).map_err(|err| err.to_string())?;
    let measured = measure(&decode(record)?)?;
    println!(
        "{}",
        serde_json::to_string_pretty(&measured).map_err(|err| err.to_string())?
    );
    Ok(())
}
fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(err) => {
            eprintln!("gpu5040-replay: {err}");
            ExitCode::from(2)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn enumerates_each_word_in_order_and_admits_840() {
        let mut count = 0;
        for word in 0..WORDS {
            let (digits, legal) = word_digits(word);
            assert_eq!(digits.iter().fold(0u32, |n, d| 4 * n + *d as u32), word);
            count += usize::from(legal);
        }
        assert_eq!(count, LEGAL_WORDS);
    }
}
