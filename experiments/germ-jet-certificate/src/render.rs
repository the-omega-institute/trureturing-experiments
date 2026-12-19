use crate::interval::{Interval, Mode, Parameters, Q};
use num_traits::One;
use serde_json::json;

fn q(value: &Q) -> String {
    if value.denom().is_one() {
        format!("({})", value.numer())
    } else {
        format!("({} / {})", value.numer(), value.denom())
    }
}
fn r(value: &Q) -> String {
    if value.denom().is_one() {
        format!("(({} : ℚ) : ℝ)", value.numer())
    } else {
        format!("(({} / {} : ℚ) : ℝ)", value.numer(), value.denom())
    }
}
fn fraction(value: &Q) -> String {
    format!("{}/{}", value.numer(), value.denom())
}
fn pair(expr: &str, real: &Interval, imag: &Interval) -> String {
    format!(
        "(({} ≤ ({expr}).re ∧ ({expr}).re ≤ {}) ∧ ({} ≤ ({expr}).im ∧ ({expr}).im ≤ {}))",
        r(&real.lo),
        r(&real.hi),
        r(&imag.lo),
        r(&imag.hi)
    )
}
fn full(pair: &str, real: &Interval, imag: &Interval) -> String {
    format!(
        "({pair} ∧ ((({} - {}) ≤ 1 / 10 ^ 15) ∧ (({} - {}) ≤ 1 / 10 ^ 15)))",
        r(&real.hi),
        r(&real.lo),
        r(&imag.hi),
        r(&imag.lo)
    )
}
fn arguments(values: &[Q]) -> String {
    values.iter().map(q).collect::<Vec<_>>().join(" ")
}
fn enclosures(m: &Mode) -> String {
    let v = m.v;
    let expr = format!("(2 : ℂ) ^ (-c * (o5Beta {v} : ℂ))");
    let deriv = format!("-(o5Beta {v} : ℂ) * (Real.log 2 : ℂ) * {expr}");
    let term_pair = pair(&expr, &m.term_re, &m.term_im);
    let deriv_pair = pair(&deriv, &m.deriv_re, &m.deriv_im);
    let term_full = full(&term_pair, &m.term_re, &m.term_im);
    let deriv_full = full(&deriv_pair, &m.deriv_re, &m.deriv_im);
    let norm =
        "norm_num [c, o5FloorTable, phaseIndexPi, piApprox, Finset.sum_range_succ, Nat.factorial]";
    let term_args = arguments(&m.term_args);
    let deriv_args = arguments(&m.deriv_args);
    let scale = m.scale;
    let swap = m.swap;
    format!(
        "private theorem mode_{v}_enclosures : ({term_pair} ∧ {deriv_pair}) := by\n  have ht : {term_full} := by\n    apply mode_term_enclosure {v} (by norm_num) {scale} {swap} {term_args}\n    all_goals {norm}\n  have hd : {deriv_full} := by\n    apply mode_deriv_enclosure {v} (by norm_num) {deriv_args} (hterm := ht)\n    all_goals {norm}\n  exact ⟨ht.1, hd.1⟩"
    )
}
fn bounds_row(m: &Mode) -> String {
    let values = [
        &m.term_re.lo,
        &m.term_re.hi,
        &m.term_im.lo,
        &m.term_im.hi,
        &m.deriv_re.lo,
        &m.deriv_re.hi,
        &m.deriv_im.lo,
        &m.deriv_im.hi,
    ];
    format!(
        "  | {} => ⟨{}⟩",
        m.v,
        values.into_iter().map(q).collect::<Vec<_>>().join(", ")
    )
}
fn endpoints(bounds: &Interval) -> [String; 2] {
    [fraction(&bounds.lo), fraction(&bounds.hi)]
}
pub fn render() -> (String, String) {
    let parameters = Parameters::new();
    let modes: Vec<_> = (0..61).map(|i| Mode::compute(i, &parameters)).collect();
    let term_re_lo: Q = modes.iter().map(|m| &m.term_re.lo).sum();
    let term_re_hi: Q = modes.iter().map(|m| &m.term_re.hi).sum();
    let term_im_lo: Q = modes.iter().map(|m| &m.term_im.lo).sum();
    let term_im_hi: Q = modes.iter().map(|m| &m.term_im.hi).sum();
    let deriv_re_lo: Q = modes.iter().map(|m| &m.deriv_re.lo).sum();
    let re_abs = (-&term_re_lo).max(term_re_hi.clone());
    let im_abs = (-&term_im_lo).max(term_im_hi.clone());
    let dispatcher = modes
        .iter()
        .map(|m| format!("  · simpa only [modeBounds] using mode_{}_enclosures", m.v))
        .collect::<Vec<_>>()
        .join("\n");
    let mut assembly =
        include_str!("../templates/assembly.lean.in").replace("@dispatcher@", &dispatcher);
    for (marker, bound) in [
        ("@term_re_lo_sum@", &term_re_lo),
        ("@term_re_hi_sum@", &term_re_hi),
        ("@term_im_lo_sum@", &term_im_lo),
        ("@term_im_hi_sum@", &term_im_hi),
        ("@deriv_re_lo_sum@", &deriv_re_lo),
        ("@re_abs@", &re_abs),
        ("@im_abs@", &im_abs),
    ] {
        assembly = assembly.replace(marker, &r(bound));
    }
    let mut source = String::from(include_str!("../templates/header.lean"));
    source.push_str(&modes.iter().map(enclosures).collect::<Vec<_>>().join("\n"));
    source.push_str("\n\n");
    let rows = modes.iter().map(bounds_row).collect::<Vec<_>>().join("\n");
    source.push_str(&include_str!("../templates/bounds.lean.in").replace("@rows@", &rows));
    source.push_str(&assembly);
    let per_mode:Vec<_>=modes.iter().map(|m|json!({
        "v":m.v, "phase_index":m.phase_index, "quadrant":m.quadrant,
        "term_re_interval":endpoints(&m.term_re),"term_im_interval":endpoints(&m.term_im),
        "deriv_re_interval":endpoints(&m.deriv_re),"deriv_im_interval":endpoints(&m.deriv_im)
    })).collect();
    let metadata = json!({"certified_derivative_real_lower":fraction(&deriv_re_lo),
        "certified_norm_l1_bound":fraction(&(re_abs+im_abs)), "exp_order":20, "log_order":70,
        "modes":(0..61).collect::<Vec<_>>(), "per_mode":per_mode, "trig_order":10});
    (
        source,
        serde_json::to_string_pretty(&metadata).expect("serializable rational limits") + "\n",
    )
}
