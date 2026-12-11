#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

verus! {
pub fn valid_range(first: i64, last: i64) -> (accepted: bool)
    ensures accepted == (1 <= first <= last <= 1_400_000),
{
    1 <= first && first <= last && last <= 1_400_000
}

/// Classes are 0 for indefinite, 1 for singular, and 2 for positive definite.
pub fn entrywise(x_inside: bool, y_below: bool, minor: i64) -> (class: u8)
    ensures
        class <= 2,
        (class == 0) == (minor < 0),
        (class == 2) == (x_inside && y_below && minor > 0),
{
    if minor < 0 { 0 } else if x_inside && y_below && minor > 0 { 2 } else { 1 }
}

pub fn schur(x_inside: bool, beta_inside: bool) -> (class: u8)
    ensures (class == 2) == (x_inside && beta_inside), class == 1 || class == 2,
{
    if x_inside && beta_inside { 2 } else { 1 }
}
/// Certify the sign of an exact integral quadratic witness.
pub fn witness_sign(minor: i128, integral: bool, value: i128) -> (accepted: bool)
    ensures accepted == (integral && ((minor < 0 && value < 0) || (minor >= 0 && value == 0))),
{
    integral && if minor < 0 { value < 0 } else { value == 0 }
}

pub fn coverage_complete(first: i64, last: i64, classified: i64) -> (complete: bool)
    requires 1 <= first <= last <= 1_400_000,
    ensures complete == (classified == last - first + 1),
{
    classified == last - first + 1
}

/// The per-row integer numerator identity for reconstruction on the Schur grid.
pub proof fn reconstruction_identity(m: int, x: int, b: int)
    ensures ({
        let s = m*m-x*x;
        let y = m*x*x+s*b;
        (m*m*m-y)*(m*m*m+y-2*m*x*x) == s*s*(m*m-b*b)
    })
{
    let s = m*m-x*x;
    let y = m*x*x+s*b;
    assert(m*m*m-m*x*x == m*(m*m-x*x)) by(nonlinear_arith);
    assert(s*(m-b) == m*s-s*b) by(nonlinear_arith);
    assert(s*(m+b) == m*s+s*b) by(nonlinear_arith);
    assert(2*m*x*x == m*x*x+m*x*x) by(nonlinear_arith);
    assert(m*m*m-y == s*(m-b));
    assert(m*m*m+y-2*m*x*x == s*(m+b));
    assert((m-b)*(m+b)==m*m-b*b) by(nonlinear_arith);
    factor_pair(s,m-b,m+b);
}

proof fn factor_pair(s:int,a:int,b:int)
    ensures (s*a)*(s*b)==(s*s)*(a*b),
{
    assert((s*a)*(s*b)==(s*s)*(a*b)) by(nonlinear_arith);
}
}
