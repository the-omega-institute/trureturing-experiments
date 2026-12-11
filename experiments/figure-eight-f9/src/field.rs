#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

// Store the coefficients of a + bi separately, with i² = −1 over F₃.
#[cfg_attr(test, derive(Debug))]
#[cfg_attr(not(verus_keep_ghost), derive(Clone, Copy, Eq, PartialEq))]
pub struct Element(pub u8, pub u8);

verus! {
impl Element {
    pub open spec fn reduced(self) -> bool {
        self.0 < 3 && self.1 < 3
    }

    pub fn add(self, rhs: Self) -> (z: Self)
        requires self.reduced(), rhs.reduced(),
        ensures z.reduced(),
            z.0 == (self.0 as int + rhs.0 as int) % 3,
            z.1 == (self.1 as int + rhs.1 as int) % 3,
    {
        Element((self.0 + rhs.0) % 3, (self.1 + rhs.1) % 3)
    }

    pub fn neg(self) -> (z: Self)
        requires self.reduced(),
        ensures z.reduced(),
            (self.0 as int + z.0 as int) % 3 == 0,
            (self.1 as int + z.1 as int) % 3 == 0,
    {
        Element((3 - self.0) % 3, (3 - self.1) % 3)
    }

    pub fn mul(self, rhs: Self) -> (z: Self)
        requires self.reduced(), rhs.reduced(),
        ensures z.reduced(),
            z.0 == (self.0 as int * rhs.0 as int - self.1 as int * rhs.1 as int) % 3,
            z.1 == (self.0 as int * rhs.1 as int + self.1 as int * rhs.0 as int) % 3,
    {
        // Each product is at most four. Six vanishes modulo three and
        // keeps the real-coordinate subtraction in range for unsigned bytes.
        assert(self.0 as int * rhs.0 as int <= 4) by(nonlinear_arith)
            requires self.0 < 3, rhs.0 < 3;
        assert(self.0 as int * rhs.1 as int <= 4) by(nonlinear_arith)
            requires self.0 < 3, rhs.1 < 3;
        assert(self.1 as int * rhs.0 as int <= 4) by(nonlinear_arith)
            requires self.1 < 3, rhs.0 < 3;
        assert(self.1 as int * rhs.1 as int <= 4) by(nonlinear_arith)
            requires self.1 < 3, rhs.1 < 3;
        Element((6 + self.0 * rhs.0 - self.1 * rhs.1) % 3,
                (self.0 * rhs.1 + self.1 * rhs.0) % 3)
    }
}
}
