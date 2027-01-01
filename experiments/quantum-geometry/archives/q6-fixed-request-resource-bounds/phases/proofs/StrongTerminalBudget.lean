import DisjointTerminalStages
import CompleteCutCap
import JoinedTerminalFloors
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option maxRecDepth 8192

namespace D5.S0.Computability.WordNetwork.Q6After500

open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance (table observation)
open private firstHaltSame from JoinedTerminalFloors

private theorem addedFloor {pre probeLower probe finish index total : Nat}
    (probeBound : probeLower < probe) (indexBound : 34305711676939212176 ≤ index)
    (time : pre + probe + finish + index < total) :
    pre + probeLower + finish + 34305711676939212176 < total := by omega

theorem originalStrongTerminalBudget (r : Nat) (width : r ≤ 127) :
    ∃ (pre finish spent : Nat) (out : Tape),
      pre + (2 : Nat) ^ ((2 : Nat) ^ (r+3)) + finish + 34305711676939212176 < spent+1 ∧
      4 * ((2 : Nat) ^ ((2 : Nat) ^ 952) + 4) ≤ out.right.length ∧
      out.left = [] ∧ observation out = some requested ∧
      (∀ budget ≤ spent, run table budget startConfig = none) ∧
      ∀ extra, run table (spent+1+extra) startConfig = some (.inr (true,out)) := by
  obtain ⟨pre, _, finish, _, time, _, _, _, witness,
    _, _, _, _, probeBound, indexBound, timeBound, _, early, late⟩ :=
    disjointTerminalStages r width
  obtain ⟨_, spent, last, out, _, _, empty, _, path, stop, _, decision, earlyOut, lateOut⟩ :=
    original_absolute_first
  have same := firstHaltSame table startConfig early earlyOut (late 0) (lateOut 0)
  have valid := Roadmap45.RawPorts.request_initial_valid Roadmap45.PositiveIdentityJoin.originalRequest
  have stationary := tick_valid table last (advances_valid path valid).1
  rw [stop] at stationary
  have rightFloor : 4 * ((2 : Nat) ^ ((2 : Nat) ^ 952) + 4) ≤ out.size :=
    stationary.symm ▸ (Roadmap45.CompleteCutCap.path_floor path).1
  rw [Tape.size,empty,List.length_nil,Nat.zero_add] at rightFloor
  exact ⟨pre, finish, spent, out, same.1 ▸ addedFloor probeBound indexBound timeBound,
    rightFloor, empty, decision, earlyOut, lateOut⟩

#print axioms originalStrongTerminalBudget
end D5.S0.Computability.WordNetwork.Q6After500
