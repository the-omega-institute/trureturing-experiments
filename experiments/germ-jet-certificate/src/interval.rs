use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{One, Signed, ToPrimitive};

pub type Q = BigRational;
const FLOORS: [i32; 61] = [
    1, 3, 4, 6, 8, 9, 11, 12, 14, 16, 17, 19, 21, 22, 24, 25, 27, 29, 30, 32, 33, 35, 37, 38, 40,
    42, 43, 45, 46, 48, 50, 51, 53, 55, 56, 58, 59, 61, 63, 64, 66, 67, 69, 71, 72, 74, 76, 77, 79,
    80, 82, 84, 85, 87, 88, 90, 92, 93, 95, 97, 98,
];

fn integer(i: i32) -> Q {
    Q::from_integer(i.into())
}
fn ratio(n: i128, denominator: i128) -> Q {
    Q::new(n.into(), denominator.into())
}
fn floor(value: &Q, unit: &BigInt) -> Q {
    Q::new(
        (value.numer() * unit).div_floor(value.denom()),
        unit.clone(),
    )
}
fn ceil(value: &Q, unit: &BigInt) -> Q {
    Q::new((value.numer() * unit).div_ceil(value.denom()), unit.clone())
}
fn nearest(value: &Q, unit: &BigInt) -> Q {
    let lo = floor(value, unit);
    let hi = &lo + Q::new(BigInt::one(), unit.clone());
    if value - &lo <= &hi - value { lo } else { hi }
}
fn factorial(n: i32) -> BigInt {
    (1..=n).map(BigInt::from).product()
}
fn term(x: &Q, exponent: i32) -> Q {
    x.pow(exponent) / factorial(exponent)
}
fn exp_poly(x: &Q) -> Q {
    (0..20).map(|i| term(x, i)).sum()
}
fn trig_poly(x: &Q, odd: bool) -> Q {
    (0..10)
        .map(|i| {
            let term = term(x, 2 * i + i32::from(odd));
            if i % 2 == 0 { term } else { -term }
        })
        .sum()
}
fn decimal_unit(digits: u32) -> BigInt {
    BigInt::from(10).pow(digits)
}

pub struct Parameters {
    log_lo: Q,
    log_hi: Q,
    phi_lo: Q,
    phi_hi: Q,
    c_re: Q,
    c_im: Q,
    pi: Q,
    pi_error: Q,
    bound_unit: BigInt,
    taylor_unit: BigInt,
}
impl Parameters {
    pub fn new() -> Self {
        let log: Q = (1..=70).map(|i| ratio(1, (1_i128 << i) * i)).sum();
        let log_error = ratio(1, 1_i128 << 70);
        Self {
            log_lo: &log - &log_error,
            log_hi: log + log_error,
            phi_lo: ratio(8090169943749474241, 5 * 10_i128.pow(18)),
            phi_hi: ratio(161803398874989484821, 10_i128.pow(20)),
            c_re: ratio(23815329946211908, 10_i128.pow(17)),
            c_im: ratio(5256712292901926, 10_i128.pow(15)),
            pi: ratio(314159265358979323846, 10_i128.pow(20)),
            pi_error: ratio(1, 10_i128.pow(19)),
            bound_unit: decimal_unit(18),
            taylor_unit: decimal_unit(20),
        }
    }
}

pub struct Interval {
    pub lo: Q,
    pub hi: Q,
}
impl Interval {
    fn enclose(center: &Q, radius: &Q, unit: &BigInt) -> Self {
        Self {
            lo: floor(&(center - radius), unit),
            hi: ceil(&(center + radius), unit),
        }
    }
    fn max_error(&self, center: &Q) -> Q {
        (center - &self.lo).max(&self.hi - center)
    }
}
pub struct Mode {
    pub v: usize,
    pub quadrant: u32,
    pub phase_index: u32,
    pub swap: bool,
    pub scale: i32,
    pub term_re: Interval,
    pub term_im: Interval,
    pub deriv_re: Interval,
    pub deriv_im: Interval,
    pub term_args: Vec<Q>,
    pub deriv_args: Vec<Q>,
}
impl Mode {
    pub fn compute(v: usize, p: &Parameters) -> Self {
        let i = i32::try_from(v).unwrap();
        let offset = integer(FLOORS[v] - 1 - i);
        let beta_lo = &offset + integer(i) * &p.phi_lo;
        let beta_hi = offset + integer(i) * &p.phi_hi;
        let x_lo = floor(&(&p.c_re * &beta_lo * &p.log_lo), &p.bound_unit);
        let x_hi = ceil(&(&p.c_re * &beta_hi * &p.log_hi), &p.bound_unit);
        let theta_lo = floor(&(&p.c_im * &beta_lo * &p.log_lo), &p.bound_unit);
        let theta_hi = ceil(&(&p.c_im * &beta_hi * &p.log_hi), &p.bound_unit);
        let amp_lo = floor(&(&beta_lo * &p.log_lo), &p.bound_unit);
        let amp_hi = ceil(&(&beta_hi * &p.log_hi), &p.bound_unit);
        let two = integer(2);
        let theta_mid = (&theta_lo + &theta_hi) / &two;
        // Only the choice of quadrant uses the historical binary64 approximation of pi.
        let quadrant =
            (theta_mid.to_f64().unwrap() / std::f64::consts::FRAC_PI_2).round_ties_even() as u32;
        let (phase_index, swap, negative) = crate::policy::phase(quadrant);
        let (phase_lo, phase_hi) = if swap {
            (
                &theta_lo - (&p.pi + &p.pi_error) / &two,
                &theta_hi - (&p.pi - &p.pi_error) / &two,
            )
        } else {
            (theta_lo.clone(), theta_hi.clone())
        };
        let index = Q::from_integer(phase_index.into());
        let r0 = (&phase_lo + &phase_hi) / &two - &index * &p.pi;
        let pi_err = &index * &p.pi_error;
        let r_delta = (&phase_hi - &phase_lo) / &two + &pi_err;
        let cos_poly = trig_poly(&r0, false);
        let sin_poly = trig_poly(&r0, true);
        let cos0 = nearest(&cos_poly, &p.taylor_unit);
        let sin0 = nearest(&sin_poly, &p.taylor_unit);
        let cos_base_err = term(&r0.abs(), 20) + (cos_poly - &cos0).abs();
        let sin_base_err = term(&r0.abs(), 21) + (sin_poly - &sin0).abs();
        let cos_err = ceil(&(&r_delta + &cos_base_err), &p.taylor_unit);
        let sin_err = ceil(&(&r_delta + &sin_base_err), &p.taylor_unit);
        let scale = (x_hi.to_f64().unwrap().ceil() as i32).max(1);
        let q_lo = -&x_hi / integer(scale);
        let q_hi = -&x_lo / integer(scale);
        let exp_rem = |x: &Q| term(&x.abs(), 20) * ratio(21, 20);
        let base_lo = floor(&(exp_poly(&q_lo) - exp_rem(&q_lo)), &p.taylor_unit);
        let base_hi = ceil(&(exp_poly(&q_hi) + exp_rem(&q_hi)), &p.taylor_unit);
        let exp_lo = floor(&base_lo.pow(scale), &p.taylor_unit);
        let exp_hi = ceil(&base_hi.pow(scale), &p.taylor_unit);
        let exp0 = (&exp_lo + &exp_hi) / &two;
        let exp_err = (&exp_hi - &exp_lo) / &two;
        let sign = if negative { -Q::one() } else { Q::one() };
        let (theta_cos0, theta_sin0, theta_cos_err, theta_sin_err) = if swap {
            (-&sign * &sin0, &sign * &cos0, &sin_err, &cos_err)
        } else {
            (&sign * &cos0, &sign * &sin0, &cos_err, &sin_err)
        };
        let term_re0 = &exp0 * &theta_cos0;
        let term_im0 = -&exp0 * &theta_sin0;
        let term_re = Interval::enclose(
            &term_re0,
            &(&exp_err + exp0.abs() * theta_cos_err),
            &p.bound_unit,
        );
        let term_im = Interval::enclose(
            &term_im0,
            &(&exp_err + exp0.abs() * theta_sin_err),
            &p.bound_unit,
        );
        let re_error = term_re.max_error(&term_re0);
        let im_error = term_im.max_error(&term_im0);
        let amp0 = (&amp_lo + &amp_hi) / &two;
        let amp_err = (&amp_hi - &amp_lo) / &two;
        let deriv_re = Interval::enclose(
            &(-&amp0 * &term_re0),
            &(&amp_err + amp0.abs() * &re_error),
            &p.bound_unit,
        );
        let deriv_im = Interval::enclose(
            &(-&amp0 * &term_im0),
            &(&amp_err + amp0.abs() * &im_error),
            &p.bound_unit,
        );
        let term_args = [
            &beta_lo,
            &beta_hi,
            &x_lo,
            &x_hi,
            &theta_lo,
            &theta_hi,
            &phase_lo,
            &phase_hi,
            &r0,
            &r_delta,
            &pi_err,
            &q_lo,
            &q_hi,
            &base_lo,
            &base_hi,
            &exp_lo,
            &exp_hi,
            &exp0,
            &exp_err,
            &cos0,
            &sin0,
            &cos_base_err,
            &sin_base_err,
            &cos_err,
            &sin_err,
            &theta_cos0,
            &theta_sin0,
            theta_cos_err,
            theta_sin_err,
            &term_re.lo,
            &term_re.hi,
            &term_im.lo,
            &term_im.hi,
        ]
        .into_iter()
        .cloned()
        .collect();
        let deriv_args = [
            &beta_lo,
            &beta_hi,
            &exp0,
            &theta_cos0,
            &theta_sin0,
            &re_error,
            &im_error,
            &term_re.lo,
            &term_re.hi,
            &term_im.lo,
            &term_im.hi,
            &amp0,
            &amp_err,
            &deriv_re.lo,
            &deriv_re.hi,
            &deriv_im.lo,
            &deriv_im.hi,
        ]
        .into_iter()
        .cloned()
        .collect();
        Self {
            v,
            quadrant,
            phase_index,
            swap,
            scale,
            term_re,
            term_im,
            deriv_re,
            deriv_im,
            term_args,
            deriv_args,
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use num_traits::Zero;
    #[test]
    fn negative_rounding_and_ties() {
        let unit = BigInt::from(10);
        assert_eq!(floor(&ratio(-3, 20), &unit), ratio(-2, 10));
        assert_eq!(ceil(&ratio(-3, 20), &unit), ratio(-1, 10));
        assert_eq!(nearest(&ratio(-3, 20), &unit), ratio(-2, 10));
        assert_eq!(nearest(&ratio(3, 20), &unit), ratio(1, 10));
        assert_eq!(floor(&Q::zero(), &unit), Q::zero());
    }
}
