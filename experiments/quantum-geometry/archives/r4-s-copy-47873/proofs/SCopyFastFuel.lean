import SCopyFastPages
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false

namespace Roadmap45.R4SCopy.K2Long

open Roadmap45.PackedReplay
open private fetch applyRaw from PackedStep

private def fastOnce (states : Nat) : Result → Option Result
  | .inl result => some (.inl result)
  | .inr p =>
    let i := 4*p.state+peek p.tape.right
    applyRaw states (((fastPage (i/64)) >>> (16*(i%64))) % 65536) p

private theorem sameOnce (states : Nat) (p : Result) :
    fastOnce states p = once states pages p := by
  cases p with
  | inl value => rfl
  | inr position => simp only [fastOnce, once, step, fetch, page_agreement]

def fastStage (states : Nat) : Nat → Result → Option Result
  | 0, p => fastOnce states p
  | n+1, p =>
    match fastStage states n p with
    | some (.inl terminal) => some (.inl terminal)
    | some (.inr next) => fastStage states n (.inr next)
    | none => none

private theorem sameStage (states : Nat) (n : Nat) (p : Result) :
    fastStage states n p = stage states pages n p := by
  induction n generalizing p with
  | zero => exact sameOnce states p
  | succ n ih =>
    rw [fastStage, stage, ih]
    cases seen : stage states pages n p with
    | none => rfl
    | some mid =>
      cases mid with
      | inl done => rfl
      | inr next => exact ih (.inr next)

def fastStages (states : Nat) : List Nat → Result → Option Result
  | [], p => some p
  | b::bs, p =>
    match fastStage states b p with
    | none => none
    | some middle => fastStages states bs middle

theorem sameStages (states : Nat) (powers : List Nat) (p : Result) :
    fastStages states powers p = stages states pages powers p := by
  induction powers generalizing p with
  | nil => rfl
  | cons b bs ih =>
    rw [fastStages, stages, sameStage]
    cases seen : stage states pages b p with
    | none => rfl
    | some middle => exact ih middle

#print axioms sameStages
end Roadmap45.R4SCopy.K2Long
