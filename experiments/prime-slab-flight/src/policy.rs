#![allow(unexpected_cfgs)]
#[cfg(not(verus_keep_ghost))]
use verus_builtin_macros::verus;
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

verus! {
pub fn allowance(pilot: bool, wall: u128, spent: u64, interrupted: bool) -> (ns: u128)
    ensures
        ns <= wall,
        interrupted ==> ns == 0,
        !interrupted && !pilot ==> ns == wall,
        pilot && spent >= 600_000_000_000u64 ==> ns == 0,
        !interrupted && pilot && spent < 600_000_000_000u64 ==>
            ns as int == if (wall as int) < 600_000_000_000int - spent as int {
                wall as int
            } else { 600_000_000_000int - spent as int },
{
    if interrupted { return 0; }
    if !pilot { return wall; }
    if spent >= 600_000_000_000u64 { return 0; }
    let remaining = (600_000_000_000u64 - spent) as u128;
    if remaining < wall { remaining } else { wall }
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Stop { Signal, Clock, Pilot, Disk, Continue }

pub fn decide(signal: bool, deadline_passed: bool, pilot: bool, spent: u64, free: u64) -> (stop: Stop)
    ensures
        (stop == Stop::Signal) == signal,
        (stop == Stop::Clock) == (!signal && deadline_passed),
        (stop == Stop::Pilot) == (!signal && !deadline_passed && pilot && spent >= 600_000_000_000u64),
        (stop == Stop::Disk) == (!signal && !deadline_passed && !(pilot && spent >= 600_000_000_000u64) && free < 2_147_483_648u64),
        (stop == Stop::Continue) == (!signal && !deadline_passed && !(pilot && spent >= 600_000_000_000u64) && free >= 2_147_483_648u64),
{
    if signal { Stop::Signal } else if deadline_passed { Stop::Clock }
    else if pilot && spent >= 600_000_000_000u64 { Stop::Pilot }
    else if free < 2_147_483_648u64 { Stop::Disk } else { Stop::Continue }
}
}
