import ShortTick
set_option autoImplicit false
namespace D5.S0.Rewriting.P4Radix.Checker
open D5.S0.Computability.WordNetwork
open Nat.Partrec (Code)
open TypedSKCodec (Bits)
open TypedSKValueCodec (bitCode packInput)
open TypedSKExecutableAcceptance (checkingTarget)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit comp pair repeatStep
  dispatch_value comp_eval pair_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode
open private tag from Six03

/-- Keep the live state as well as terminal observations, and report
window exhaustion before losing any word. -/
def trace (net : Program 4008) (d : Nat) : Nat → Config → Option Outcome
  | 0,c => some (.next c)
  | n+1,c =>
    match Six.clip d (tick net c) with
    | some (.next c') => trace net d n c'
    | out => out

private theorem frozen (net : Program 4008) (d i q : Nat) (t : Tape) (h : i ≠ 0) :
    Scalar.value (advance net d) (Six.frame d i q t) = Six.frame d i q t := by
  simp only [advance, dispatch_value, tag, comp, fst, arg, id_eq, Six.frame, Nat.unpair_pair,
    ite_eq_right h]

private theorem freezeStop (net : Program 4008) (d i : Nat) (h : i ≠ 0) :
    Scalar.value (advance net d) (Six.stop i) = Six.stop i := by
  simp only [advance, dispatch_value, tag, comp, fst, arg, id_eq, Six.stop, Nat.unpair_pair,
    ite_eq_right h]

private theorem iteration (net : Program 4008) (d n : Nat) (c : Config) (h : Six.fits d c.tape) :
    ((Scalar.value (advance net d))^[n]) (Six.start d c) = Six.observe d (trace net d n c) := by
  induction n generalizing c with
  | zero => rfl
  | succ n ih =>
    rw [Function.iterate_succ_apply, advance_value net d c h, trace]
    cases hs : tick net c with
    | next c' =>
      by_cases ok : Six.fits d c'.tape
      · simp only [Six.clip, ite_eq_left ok, Six.observe]
        exact ih c' ok
      · simp only [Six.clip, ite_eq_right ok, Six.observe]
        exact Function.iterate_fixed (freezeStop net d 3 (by decide)) n
    | halt b t =>
      simp only [Six.clip, Six.observe]
      exact Function.iterate_fixed (frozen net d _ 0 t (by cases b <;> decide)) n
    | invalid fault =>
      cases fault
      · exact Function.iterate_fixed (freezeStop net d 1 (by decide)) n
      · exact Function.iterate_fixed (freezeStop net d 2 (by decide)) n

def bounded (net : Program 4008) (d : Nat) : Code := Scalar.code (repeatStep (advance net d))

theorem bounded_exact (net : Program 4008) (d n : Nat) (c : Config) (h : Six.fits d c.tape) :
    (bounded net d).eval (Nat.pair (Six.start d c) n) = Part.some (Six.observe d (trace net d n c)) := by
  rw [bounded, Scalar.correct]
  simp only [repeatStep, Nat.unpair_pair, iteration net d n c h]

theorem source_exact (net : Program 4008) (d n : Nat) (c : Config) (o : Outcome)
    (h : trace net d n c = some o) : run net n c = Six.rawResult o := by
  induction n generalizing c with
  | zero => rw [trace] at h; cases h; rfl
  | succ n ih =>
    rw [trace] at h
    rw [run]
    cases hs : tick net c <;> rw [hs] at h
    case next c' =>
      by_cases ok : Six.fits d c'.tape
      · simp only [Six.clip, ite_eq_left ok] at h
        exact ih c' h
      · simp [Six.clip, ok] at h
    case invalid e => cases h; rfl
    case halt b t => cases h; rfl

def code : Code := .comp (bounded p 6) Joint.startWithFuel

def status : Code := .comp (.comp .left (.comp .left .left)) code

theorem start_match (bs : Bits) : initial Six.table bs = checkingTarget.initial bs := by
  change initial Six.table bs = initial TypedSKCheckNetwork.network bs
  simp only [initial, TypedSKCheckNetwork.compact_start, show Six.table.start.val = 0 by rfl]
  rfl

theorem exact_run (bs : Bits) (n : Nat) (h : bs.length ≤ 64) :
    code.eval (packInput (bs,n)) =
      Part.some (Six.observe 6 (trace p 6 n (checkingTarget.initial bs))) := by
  have fit : Six.fits 6 (checkingTarget.initial bs).tape := by
    rw [← start_match]
    simpa [Six.fits, initial] using h
  rw [code, comp_eval, Joint.startWithFuel, pair_eval, comp_eval, left_eval, right_eval]
  simp only [packInput, Nat.unpair_pair, Part.bind_some, Part.map_some,
    ImportWord.loader_exact 6 bs h, start_match, bounded_exact p _ _ _ fit]

theorem split_run (bs : Bits) (n : Nat) (h : bs.length ≤ 64) (cap : packInput (bs,n) < 2^4096) :
    code.evaln (2^4096) (packInput (bs,n)) =
      (bounded p 6).evaln (2^4096) (Nat.pair (Six.start 6 (checkingTarget.initial bs)) n) := by
  have front := Joint.actual_input bs n h cap
  rw [start_match] at front
  generalize hk : 2^4096 = k at *
  cases k with
  | zero => omega
  | succ k => simp [code, Code.evaln.eq_7, Nat.lt_succ_iff.mp cap, front]

#print axioms exact_run
#print axioms source_exact
#print axioms split_run
end D5.S0.Rewriting.P4Radix.Checker
