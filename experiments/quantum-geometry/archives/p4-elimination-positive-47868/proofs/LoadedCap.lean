import LoadedReplay
import WideChunk03
import Mathlib.Data.Nat.Size
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.LoadedCap

open Nat.Partrec (Code)
open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Rewriting.P4Radix
open TypedSK (Ty)
open TypedSKCodec (encodeInput)
open TypedSKValueCodec (bitCode packInput)
open TypedSKExecutableAcceptance (checkingTarget)
open Roadmap45.IndexedWindow (fromOriginal initialWindow asWindow load frame replay)
open Checker.Wide (evaln_comp_frame)
open LoadCheck (Hit chain both f s constHit)
open private widen enlargeSide from Widen02
open private small constant from SharedROM
open private Scalar Scalar.code Scalar.value comp pair fst snd arg lit repeatStep from D5.S0.Rewriting.TypedSKRunCode

def cap : Nat := 2 ^ 4096
def lastBudget : Nat := 133425

def bits : List Bool :=
  let a : Ty := .atom 0
  let b := Ty.arr a a
  encodeInput [b, Ty.arr b a] (.app (.var 1) (.var 0))

def subject : Nat := bitCode bits

def packed (n : Nat) : Nat := packInput (bits,n)

def initial6 : Nat := Six.start 6 (initial Six.table bits)
def initial7 : Nat := Six.start 7 (checkingTarget.initial bits)
def resident : Nat := frame 0 (checkingTarget.initial bits).state.val (initialWindow bits)

theorem subject_exact : bits.length = 50 ∧ subject = 524590384588086760116186038331 :=
  by decide +kernel

theorem retained_inputs :
    packed 0 = 275195071602276774975177874351473150284714477383168787303892 ∧
    packed 32 = 275195071602276774975177874351473150284714477383168787303924 := by
  decide +kernel

theorem packed_formula (n : Nat) (within : n ≤ lastBudget) :
    packed n = subject * subject + subject + n := by
  have lower : lastBudget ≤ subject := by decide +kernel
  have notLess : ¬ subject < n := Nat.not_lt.mpr (within.trans lower)
  simp only [packed, packInput, ← show subject = bitCode bits from rfl, Nat.pair, notLess, ite_false]

theorem packed_size (n : Nat) (within : n ≤ lastBudget) :
    (packed n).size = 198 ∧ packed n < cap := by
  have low : 2^197 ≤ packed 0 := by decide +kernel
  have high : packed lastBudget < 2^198 := by decide +kernel
  have lo : packed 0 ≤ packed n := by
    rw [packed_formula 0 (Nat.zero_le _), packed_formula n within]
    omega
  have hi : packed n ≤ packed lastBudget := by
    rw [packed_formula n within, packed_formula lastBudget le_rfl]
    omega
  have width : (packed n).size = 198 := by
    have upper := (Nat.size_le).mpr (hi.trans_lt high)
    have lower := (Nat.lt_size).mpr (low.trans lo)
    omega
  exact ⟨width, (hi.trans_lt high).trans_le (by decide +kernel)⟩

private theorem cap_shape : (cap - 1) + 1 = cap := by
  have pos : 0 < cap := Nat.two_pow_pos _
  omega

private theorem project_left (a b : Nat) (fit : Nat.pair a b < cap) :
    Code.left.evaln cap (Nat.pair a b) = some a := by
  have allowed : Nat.pair a b ≤ cap - 1 := by omega
  rw [← cap_shape, Code.evaln.eq_4]
  simp [allowed, Nat.unpair_pair]

private theorem project_right (a b : Nat) (fit : Nat.pair a b < cap) :
    Code.right.evaln cap (Nat.pair a b) = some b := by
  have allowed : Nat.pair a b ≤ cap - 1 := by omega
  rw [← cap_shape, Code.evaln.eq_5]
  simp [allowed, Nat.unpair_pair]

private theorem id_at (x : Nat) (fit : x < cap) :
    Code.id.evaln cap x = some x := by
  have allowed : x ≤ cap - 1 := by omega
  rw [← cap_shape]
  simp [Code.id, Code.evaln, allowed, Nat.pair_unpair]

private theorem pair_at (x y : Code) (n a b : Nat)
    (hx : x.evaln cap n = some a) (hy : y.evaln cap n = some b) :
    (Code.pair x y).evaln cap n = some (Nat.pair a b) := by
  have fits : n < cap := Code.evaln_bound (show a ∈ x.evaln cap n from hx)
  have allowed : n ≤ cap - 1 := by omega
  rw [← cap_shape, Code.evaln.eq_6]
  simp [allowed, cap_shape, hx, hy]


/-- The original load does not consume the passed fuel. The real bounded
64-cell loader and the two fixed representation changes determine one
initial window; the fuel is then paired with that window. -/
private theorem retain6 (n : Nat) (within : n ≤ lastBudget) :
    Joint.startWithFuel.evaln cap (packed n) = some (Nat.pair initial6 n) :=
  Joint.actual_input bits n (by decide +kernel) (packed_size n within).2

private theorem keep_input_below (n : Nat) (within : n ≤ lastBudget) :
    Nat.pair initial6 n < cap := by
  have high : Nat.pair initial6 lastBudget < cap := by decide +kernel
  by_cases equal : n = lastBudget
  · simpa [equal] using high
  · exact (Nat.pair_lt_pair_right initial6 (lt_of_le_of_ne within equal)).trans high

/-- The actual bounded loader's input to widening and window conversion is
unchanged across the whole fuel domain. The old fuel is projected away first. -/
theorem load_same (n : Nat) (within : n ≤ lastBudget) :
    load.evaln cap (packed n) = load.evaln cap (packed 0) := by
  have zero : 0 ≤ lastBudget := Nat.zero_le _
  simp only [load, Checker.Wide.start, evaln_comp_frame, retain6 n within, retain6 0 zero,
    Option.bind_some, project_left initial6 n (keep_input_below n within),
    project_left initial6 0 (keep_input_below 0 zero)]

private theorem pair_view (n : Nat) (within : n ≤ lastBudget) :
    (Code.pair load .right).evaln cap (packed n) =
      (load.evaln cap (packed n)).map (fun v => Nat.pair v n) := by
  have allowed : packed n ≤ cap - 1 := by have h := (packed_size n within).2; omega
  have right : Code.right.evaln cap (packed n) = some n :=
    project_right subject n (packed_size n within).2
  rw [← cap_shape, Code.evaln.eq_6]
  rw [cap_shape]
  simp only [allowed, guard, ite_true, right]
  cases h : load.evaln cap (packed n) <;> rfl

/-- A zero-step success of the exact observed object proves that its fixed
load succeeded. Identify the result via the original unbounded load theorem. -/
theorem load_of_measured_zero
    (measured : fromOriginal.evaln cap (packed 0) = some resident) :
    load.evaln cap (packed 0) = some resident := by
  have unfoldZero := measured
  rw [fromOriginal, evaln_comp_frame, pair_view 0 (Nat.zero_le _)] at unfoldZero
  cases result : load.evaln cap (packed 0) with
  | none => simp [result] at unfoldZero
  | some loaded =>
    have mem : loaded ∈ load.eval (packed 0) :=
      Code.evaln_sound (show loaded ∈ load.evaln cap (packed 0) from result)
    have known : load.eval (packed 0) = Part.some resident :=
      Roadmap45.IndexedWindow.load_exact bits 0 (by decide +kernel)
    rw [known] at mem
    simpa using mem

theorem fromOriginal_bounded (n : Nat) (within : n ≤ lastBudget)
    (measured : fromOriginal.evaln cap (packed 0) = some resident) :
    fromOriginal.evaln cap (packed n) =
      (replay checkingTarget.program).evaln cap (Nat.pair resident n) := by
  have fixed : load.evaln cap (packed n) = some resident :=
    (load_same n within).trans (load_of_measured_zero measured)
  rw [fromOriginal, evaln_comp_frame, pair_view n within, fixed]
  rfl

theorem from_subject (fuel : Code) (n : Nat) (within : n ≤ lastBudget)
    (produced : fuel.evaln cap subject = some n)
    (measured : fromOriginal.evaln cap (packed 0) = some resident) :
    (Code.comp fromOriginal (.pair Code.id fuel)).evaln cap subject =
      (replay checkingTarget.program).evaln cap (Nat.pair resident n) := by
  have subjectFit : subject < cap := by decide +kernel
  have packedByCode : (Code.pair Code.id fuel).evaln cap subject = some (packed n) :=
    pair_at _ _ _ _ _ (id_at subject subjectFit) produced
  rw [evaln_comp_frame, packedByCode]
  exact fromOriginal_bounded n within measured

theorem replay_entry_below (n : Nat) (within : n ≤ lastBudget) :
    Nat.pair resident n < cap - lastBudget := by
  have high : Nat.pair resident lastBudget < cap - lastBudget := by decide +kernel
  by_cases eq : n = lastBudget
  · simp [eq, high]
  · exact (Nat.pair_lt_pair_right resident (lt_of_le_of_ne within eq)).trans high


/-- These witnesses use only projections, pairing and small constants.
The same code can be checked without evaluating any source transition. -/
private theorem widen_evaln : Checker.widenCode.evaln cap initial6 = some initial7 := by
  have bound : initial6 < cap := by decide +kernel
  have inner : Hit cap (comp snd fst) initial6 := by
    exact chain (f bound) (s ((Nat.unpair_left_le _).trans_lt bound))
  have middle : Hit cap (comp enlargeSide (comp snd fst)) initial6 := by
    apply chain inner
    apply both
    · exact f ((Nat.unpair_right_le _).trans_lt ((Nat.unpair_left_le _).trans_lt bound))
    · apply both
      · exact s ((Nat.unpair_right_le _).trans_lt ((Nat.unpair_left_le _).trans_lt bound))
      · exact constHit ((Nat.unpair_right_le _).trans_lt ((Nat.unpair_left_le _).trans_lt bound))
          (by decide +kernel)
  have right : Hit cap (comp enlargeSide snd) initial6 := by
    apply chain (s bound)
    apply both
    · exact f ((Nat.unpair_right_le _).trans_lt bound)
    · exact both (s ((Nat.unpair_right_le _).trans_lt bound))
        (constHit ((Nat.unpair_right_le _).trans_lt bound) (by decide +kernel))
  have hit : Hit cap widen initial6 :=
    both (both (chain (f bound) (f ((Nat.unpair_left_le _).trans_lt bound))) middle) right
  change Checker.widenCode.evaln cap initial6 = some (Scalar.value widen initial6) at hit
  rw [hit]
  congr 1
  have fits : Six.fits 6 (checkingTarget.initial bits).tape := by
    rw [← Checker.start_match]
    simpa [Six.fits, initial] using (show bits.length ≤ 64 by decide +kernel)
  have exact := Checker.widen_exact (checkingTarget.initial bits) fits
  rw [← Checker.start_match bits] at exact
  have same : Six.start 7 (initial Six.table bits) = initial7 := by
    rw [Checker.start_match, initial7]
  rw [same, Checker.widenCode, Scalar.correct, Part.some_inj] at exact
  exact exact

private theorem asWindow_bounded : Hit cap asWindow initial7 := by
  have bound : initial7 < cap := by decide +kernel
  have leftBound : initial7.unpair.1 < cap := (Nat.unpair_left_le _).trans_lt bound
  have rightBound : initial7.unpair.2 < cap := (Nat.unpair_right_le _).trans_lt bound
  have top : Hit cap (comp fst fst) initial7 := chain (f bound) (f leftBound)
  have len : Hit cap (comp fst snd) initial7 := chain (s bound) (f rightBound)
  have dataRight : Hit cap (comp snd snd) initial7 := chain (s bound) (s rightBound)
  have zero : Hit cap (lit 0) initial7 := constHit bound (by decide +kernel)
  have head : Hit cap (constant 128) initial7 := by
    unfold constant small
    apply both <;> apply both <;> exact constHit bound (by decide +kernel)
  exact both (both top (both head (both zero len))) (both zero dataRight)

private theorem physical_zero :
    load.evaln cap (packed 0) = some resident := by
  let loaded := Scalar.value asWindow initial7
  have atWindow : (Scalar.code asWindow).evaln cap initial7 = some loaded := asWindow_bounded
  have selected := retain6 0 (Nat.zero_le _)
  have atLoader : load.evaln cap (packed 0) = some loaded := by
    simp only [load, Checker.Wide.start, evaln_comp_frame, selected,
      Option.bind_some, project_left initial6 0 (keep_input_below 0 (Nat.zero_le _)),
      widen_evaln, atWindow]
  have mem : loaded ∈ load.eval (packed 0) :=
    Code.evaln_sound (show loaded ∈ load.evaln cap (packed 0) from atLoader)
  have known : load.eval (packed 0) = Part.some resident :=
    Roadmap45.IndexedWindow.load_exact bits 0 (by decide +kernel)
  rw [known] at mem
  simpa using atLoader.trans (congrArg some (show loaded = resident by simpa using mem))

theorem loaded_for_all (n : Nat) (within : n ≤ lastBudget) :
    load.evaln cap (packed n) = some resident :=
  (load_same n within).trans physical_zero

theorem bounded_for_all (n : Nat) (within : n ≤ lastBudget) :
    fromOriginal.evaln cap (packed n) =
      (replay checkingTarget.program).evaln cap (Nat.pair resident n) := by
  rw [fromOriginal, evaln_comp_frame, pair_view n within, loaded_for_all n within]
  rfl

theorem from_fuel_producer (fuel : Code) (n : Nat) (within : n ≤ lastBudget)
    (produced : fuel.evaln cap subject = some n) :
    (Code.comp fromOriginal (.pair Code.id fuel)).evaln cap subject =
      (replay checkingTarget.program).evaln cap (Nat.pair resident n) := by
  have subjectFit : subject < cap := by decide +kernel
  have packedByCode : (Code.pair Code.id fuel).evaln cap subject = some (packed n) :=
    pair_at _ _ _ _ _ (id_at subject subjectFit) produced
  rw [evaln_comp_frame, packedByCode]
  exact bounded_for_all n within

theorem packed_by_const (n : Nat) (within : n ≤ lastBudget) :
    (Code.pair Code.id (Code.const n)).evaln cap subject = some (packed n) := by
  have subjectFit : subject < cap := by decide +kernel
  have latest : lastBudget < cap := by decide +kernel
  have constResult : (Code.const n).evaln cap subject = some n :=
    constHit subjectFit (within.trans_lt latest)
  exact pair_at _ _ _ _ _ (id_at subject subjectFit) constResult

#print axioms packed_size
#print axioms load_same
#print axioms loaded_for_all
#print axioms bounded_for_all
#print axioms from_fuel_producer
#print axioms packed_by_const
#print axioms replay_entry_below

end Roadmap45.LoadedCap
