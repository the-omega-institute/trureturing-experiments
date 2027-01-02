import PositiveFrontCapacity

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.PositiveFrontCapacity

open Nat.Partrec (Code)
open D5.S0.Rewriting
open D5.S0.Rewriting.P4Radix
open P4Radix.LoadCheck
open P4PreparedEliminationRoot (A Γ raw)
open P4Radix.ImportWord (word limit)
open P4Radix.Checker.Wide (evaln_comp_frame)
local notation "ceiling" => Roadmap45.GuardBounds.cap
open private Scalar Scalar.code Scalar.value fst comp positive from D5.S0.Rewriting.TypedSKRunCode
open private scan finish from WideElimFrame
open private buildFast from FastContextJoin
open private left_at evaln_pair_at from GuardBounds
open private id_at from LoadedCap
open private enoughCap rawCap from PositiveFrontCapacity
open private env state scan_segment scan_outside scan_append fold_stack finish_closed from WideElimFrame
open private typePayload from GoalFrameSequenceFast
open private pile from Context
open TypedSKCodec (putTokens contextTokens)
open TypedSKValueCodec (bitCode)
open Lax51Proofs.RamToTM (bitsValue)

/-- The original raw frame interpreted through the proved ordered-fields protocol. -/
private def fields := (A :: Γ).map typePayload
private def goalBits := P4WideElimFrame.frames fields
def orderedStack : Nat := pile (A :: Γ)
def scanEnd : Nat := Nat.pair (env goalBits) (state 1 [] orderedStack)
def contextFrame : Nat := bitCode (putTokens (contextTokens Γ))

private theorem rawFrame : raw = bitCode goalBits :=
  P4PreparedEliminationRoot.raw_request.symm.trans (P4BoundedOrderedFields.goal_input Γ A)

private theorem original_scan_input :
    scanInput = Nat.pair (env goalBits) (state 1 [] 0) := by
  simp only [scanInput, rawFrame, bitCode, Nat.unpair_pair, env, state]
  rfl

private theorem originalLen : goalBits.length = 75 := by
  have read := congrArg (fun n : Nat => n.unpair.1) rawFrame
  simp only [bitCode, Nat.unpair_pair] at read
  exact read.symm.trans (by decide +kernel)

private theorem originalData : bitsValue goalBits = raw.unpair.2 := by
  have read := congrArg (fun n : Nat => n.unpair.2) rawFrame
  simpa only [bitCode, Nat.unpair_pair] using read.symm

/-- This determines the exact expected configuration of the original scan.
Its bounded counterpart remains an independent obligation. -/
theorem scanSemanticAtInput : Scalar.value (scan 0 80) scanInput = scanEnd := by
  have fit : bitsValue goalBits < limit 7 := by rw [originalData]; decide +kernel
  have fits : ∀ field ∈ fields, field.length ≤ 20 := by
    intro field found
    simp only [fields, Γ, List.map_cons, List.map_nil, List.mem_cons, List.not_mem_nil, or_false] at found
    rcases found with rfl | rfl | rfl <;> decide +kernel
  have count : goalBits.length + (80-goalBits.length) = 80 := by rw [originalLen]
  have start := scan_segment [] goalBits [] (state 1 [] 0) (by simpa only [List.nil_append, List.append_nil] using fit)
  simp only [List.nil_append, List.append_nil, List.length_nil] at start
  have fold := fold_stack fields 0 fits
  rw [original_scan_input, ← count, scan_append, Nat.zero_add, start,
    scan_outside _ _ _ _ (Nat.le_refl _) fit]
  rw [scanEnd, goalBits, fold]
  rfl

def materialEnd : Nat := Nat.pair (Nat.pair 75 (word 7 raw.unpair.2)) (state 1 [] orderedStack)

theorem stableSizes : scanInput.size = 498 ∧ orderedStack.size = 89 ∧ materialEnd.size = 705 := by decide +kernel

theorem knownScanEnd : scanEnd = materialEnd := by simp only [scanEnd, materialEnd, env, originalLen, originalData]

def contextBuildInput : Nat := Nat.pair orderedStack raw.unpair.1

/-- The context builder consumes the actual closed stack and original declared
width. The surrounding positive guard applies it at the same cap. -/
theorem contextAfterReader
    (parsed : P4BoundedOrderedFields.reader.evaln ceiling raw = some orderedStack) :
    FastContextJoin.context.evaln ceiling raw =
      (Scalar.code buildFast).evaln ceiling contextBuildInput := by
  have l : Code.left.evaln ceiling raw = some raw.unpair.1 := by
    simpa only [Nat.pair_unpair] using left_at raw.unpair.1 raw.unpair.2
      (by rw [Nat.pair_unpair]; exact rawCap)
  have args : (Code.pair P4BoundedOrderedFields.reader .left).evaln ceiling raw =
      some contextBuildInput := evaln_pair_at _ _ _ _ _ parsed l
  have nonzero : Scalar.value fst contextBuildInput ≠ 0 := by decide +kernel
  have inputFits : contextBuildInput < ceiling := by decide +kernel
  have flagFits : B 512 (Scalar.value fst contextBuildInput) := by unfold B; decide +kernel
  have test : (Code.comp (Scalar.code positive) .left).evaln ceiling contextBuildInput = some 1 := by
    have hit := chain (f inputFits) (flagHit enoughCap flagFits)
    have eq : Scalar.value (comp positive fst) contextBuildInput = 1 := by
      simp only [comp, positive, nonzero, ite_false]
    exact hit.trans (congrArg some eq)
  have retained := evaln_pair_at _ _ _ _ _ (id_at contextBuildInput inputFits) test
  rw [FastContextJoin.context, evaln_comp_frame, args, Option.bind_some]
  change (Code.comp (.prec .zero (.comp (Scalar.code buildFast) .left))
    (.pair .id (.comp (Scalar.code positive) .left))).evaln ceiling contextBuildInput = _
  rw [evaln_comp_frame, retained, Option.bind_some]
  exact GuardBounds.guarded_prec_one _ _ (by decide +kernel) (by decide +kernel)


theorem widthAfterReaderAndBuild
    (parsed : P4BoundedOrderedFields.reader.evaln ceiling raw = some orderedStack)
    (built : (Scalar.code buildFast).evaln ceiling contextBuildInput = some contextFrame) :
    ContextWidthRepair.widthCode.evaln ceiling raw = some 38 := by
  rw [ContextWidthRepair.widthCode, evaln_comp_frame, contextAfterReader parsed,
    built, Option.bind_some]
  have frame : Nat.pair 38 contextFrame.unpair.2 = contextFrame := by decide +kernel
  have fit : Nat.pair 38 contextFrame.unpair.2 < ceiling := by decide +kernel
  rw [← frame]
  exact left_at _ _ fit

open private Scalar.correct lit snd pair choose arg inc from D5.S0.Rewriting.TypedSKRunCode
open private negativeAt select once invertBit from UnifiedDispatch
open private evaln_pair_of_hits onceZero from PositiveFrontCapacity
open private cap_split right_at from GuardBounds
open private phase length buffer from WideElimFrame
open private D5.S0.Rewriting.P4WideElimFrame.closed from WideElimFrame
open private branch from AtomSingleTest
open private equalFlag equalFlag_value from PairBoundaryCode

private theorem ample {k : Nat} (h : 2^4095 ≤ k) : 2^2049 ≤ k :=
  (Nat.pow_le_pow_right (by decide) (by decide : 2049 ≤ 4095)).trans h

private theorem ampleCap : 2^4095 ≤ ceiling := by decide +kernel
private theorem ampleBefore : 2^4095 ≤ ceiling-1 := by decide +kernel

private theorem inputMargin {k x : Nat} (h : 2^4095 ≤ k) (hx : B 3072 x) :
    x < k-1 := by
  have strict := (Nat.pow_lt_pow_right (by decide : 1 < 2) (by decide : 3072 < 4095)).trans_le h
  unfold B at hx
  omega

private theorem leftProject {k x : Nat} (full : x < k) :
    Code.left.evaln k x = some x.unpair.1 := f full

/-- The actual inversion of the select flag inside the original base call.
The input can be wider than the narrow compare or dispatch data. -/
private theorem invertSelect {k x b : Nat} (h : 2^4095 ≤ k) (domain : B 1536 (Nat.pair x b)) (hb : b ≤ 1) :
    (Scalar.code invertBit).evaln k (Nat.pair x b) =
      some (if b = 0 then 1 else 0) := by
  let input := Nat.pair x b
  -- The first coordinate at this boundary is the 705-bit actual resident.
  have inputFit := inputMargin h (grow domain (by decide))
  have frameFit (a : Nat) (smallA : a ≤ 1) : Nat.pair input a < k-1 :=
    inputMargin h (bound domain (small (by decide) smallA))
  have atK : input < k := by omega
  have test : (Code.pair .id (.comp (Scalar.code positive) .right)).evaln k input =
      some (Nat.pair input (if b = 0 then 0 else 1)) := by
    have bv : Scalar.value snd input = b := by simp only [snd, input, Nat.unpair_pair]
    have tested := chain (s atK) (bv.symm ▸ flagHit (ample h) (small (by decide) hb))
    have ret := both (idHit atK) tested
    simpa only [Hit, pair, comp, arg, id_eq, positive, snd, input, Nat.unpair_pair] using ret
  change (Code.comp (.prec (Scalar.code (lit 1)) (.comp (Scalar.code (lit 0)) .left))
    (.pair .id (.comp (Scalar.code positive) .right))).evaln k input = _
  rw [evaln_comp_frame, test, Option.bind_some]
  obtain ⟨prev, eq⟩ : ∃ prev, k = prev + 1 := ⟨k-1, by omega⟩
  by_cases zero : b = 0
  · rw [ite_eq_left zero, ite_eq_left zero]
    have bound := frameFit 0 (by decide)
    rw [eq] at bound atK ⊢
    simp only [Code.evaln.eq_8, show Nat.pair input 0 ≤ prev from by omega,
      Nat.unpaired, Nat.unpair_pair, Option.bind_eq_bind]
    exact constHit atK (by omega)
  · rw [ite_eq_right zero, ite_eq_right zero]
    have bound0 := frameFit 0 (by decide)
    have bound1 := frameFit 1 le_rfl
    rw [eq] at bound0 bound1 atK ⊢
    have pre : (Code.prec (Scalar.code (lit 1)) (.comp (Scalar.code (lit 0)) .left)).evaln
        prev (Nat.pair input 0) = some 1 := by
      cases prev with
      | zero => omega
      | succ n =>
        simp only [Code.evaln.eq_8, show Nat.pair input 0 ≤ n from by omega,
          Nat.unpaired, Nat.unpair_pair, Option.bind_eq_bind]
        exact constHit ((Nat.left_le_pair _ _).trans_lt (by omega : Nat.pair input 0 < n+1)) (by omega)
    have step : (Code.comp (Scalar.code (lit 0)) .left).evaln (prev+1)
        (Nat.pair input (Nat.pair 0 1)) = some 0 := by
      have fit : Nat.pair input (Nat.pair 0 1) < prev+1 := by change Nat.pair input 1 < prev+1; omega
      have l : Code.left.evaln (prev+1) (Nat.pair input (Nat.pair 0 1)) = some input := by
        simpa only [Nat.unpair_pair] using leftProject fit
      rw [evaln_comp_frame, l, Option.bind_some]
      exact constHit atK (by omega)
    simp only [Code.evaln.eq_8, show Nat.pair input 1 ≤ prev from by omega,
      Nat.unpaired, Nat.unpair_pair, Option.bind_eq_bind,
      _root_.guard, ite_true, Option.pure_def, Option.bind_some]
    change ((Code.prec (Scalar.code (lit 1)) (.comp (Scalar.code (lit 0)) .left)).evaln
      prev (Nat.pair input 0)).bind
      (fun a => (Code.comp (Scalar.code (lit 0)) .left).evaln (prev+1)
        (Nat.pair input (Nat.pair 0 a))) = _
    rw [pre, Option.bind_some, step]


private theorem baseSelect {k y b : Nat} (h : 2^4095 ≤ k) (hy : B 768 y) (hb : b ≤ 1)
    (neg : Code) :
    (negativeAt neg).evaln k (Nat.pair y b) =
      (once neg).evaln k (Nat.pair y (if b = 0 then 1 else 0)) := by
  have fmt : B 1536 (Nat.pair y b) := bound hy (small (by decide) hb)
  have full : Nat.pair y b < k :=
    (inputMargin h (grow fmt (by decide))).trans_le (Nat.sub_le _ _)
  have proj : Code.left.evaln k (Nat.pair y b) = some y := by
    simpa only [Nat.unpair_pair] using leftProject full
  have args := evaln_pair_of_hits _ _ proj (invertSelect h fmt hb)
  rw [negativeAt, evaln_comp_frame, args, Option.bind_some]

private theorem selectAt {y b : Nat} (hy : B 768 y) (hb : b ≤ 1) (pos neg : Code) :
    (select pos neg).evaln ceiling (Nat.pair y b) =
      (if b = 0 then neg else pos).evaln ceiling y := by
  let x := Nat.pair y b
  have hx : B 1536 x := bound hy (small (by decide) hb)
  have fmt := (inputMargin ampleCap (grow hx (by decide))).trans_le (Nat.sub_le _ _)
  have right := right_at y b fmt
  have keep : (Code.pair Code.id .right).evaln ceiling (Nat.pair y b) = some (Nat.pair x b) :=
    evaln_pair_at _ _ _ _ _ (id_at x fmt) right
  have bounds (flag : Nat) (tiny : flag ≤ 1) : Nat.pair x flag < ceiling-1 :=
    inputMargin ampleCap (bound hx (small (by decide) tiny))
  have yBounds (flag : Nat) (tiny : flag ≤ 1) : Nat.pair y flag < ceiling-1 :=
    inputMargin ampleCap (grow (bound hy (small (by decide) tiny)) (by decide : 1536 ≤ 3072))
  simp only [select, evaln_comp_frame, keep, Option.bind_some]
  change (Code.prec (negativeAt neg) (.comp (.comp pos .left) .left)).evaln
    ceiling (Nat.pair x b) = _
  rcases (show b = 0 ∨ b = 1 by omega) with eq|eq
  · have fit := bounds 0 (by decide)
    rw [eq, ite_eq_left rfl, ← cap_split, Code.evaln.eq_8]
    simp only [show Nat.pair x 0 ≤ ceiling-1 from by omega, Nat.unpaired, Nat.unpair_pair,
      Option.bind_eq_bind, cap_split]
    have base := baseSelect ampleCap hy (show 0 ≤ 1 by decide) neg
    change (negativeAt neg).evaln ceiling (Nat.pair y b) = _
    rw [eq, base, ite_eq_left rfl, once]
    exact GuardBounds.guarded_prec_one y neg ((yBounds 1 le_rfl).trans_le (Nat.sub_le _ _))
      (yBounds 0 (by decide))
  · have fit := bounds 1 le_rfl
    have baseFit := bounds 0 (by decide)
    have skipped : (negativeAt neg).evaln (ceiling-1) x = some 0 := by
      change (negativeAt neg).evaln (ceiling-1) (Nat.pair y b) = _
      rw [eq, baseSelect ampleBefore hy le_rfl, ite_eq_right one_ne_zero]
      exact onceZero (yBounds 0 (by decide))
    have base : (Code.prec (negativeAt neg) (.comp (.comp pos .left) .left)).evaln
        (ceiling-1) (Nat.pair x 0) = some 0 := by
      generalize hk : ceiling-1 = k at skipped baseFit ⊢
      cases k with
      | zero => omega
      | succ k =>
        simp only [Code.evaln.eq_8, Nat.lt_succ_iff.mp baseFit, Nat.unpaired, Nat.unpair_pair,
          Option.bind_eq_bind]
        exact skipped
    have projected : Code.left.evaln ceiling x = some y := left_at _ _ fmt
    have lifted : Code.left.evaln ceiling (Nat.pair x (Nat.pair 0 0)) = some x :=
      left_at _ _ (show Nat.pair x 0 < ceiling from by omega)
    have successor : (Code.comp (.comp pos .left) .left).evaln ceiling
        (Nat.pair x (Nat.pair 0 0)) = pos.evaln ceiling y := by
      rw [evaln_comp_frame, lifted, Option.bind_some, evaln_comp_frame, projected, Option.bind_some]
    rw [eq, ite_eq_right one_ne_zero, ← cap_split, Code.evaln.eq_8]
    simp only [show Nat.pair x 1 ≤ ceiling-1 from by omega, Nat.unpaired, Nat.unpair_pair,
      Option.bind_eq_bind, _root_.guard, ite_true, Option.pure_def, Option.bind_some, cap_split]
    change ((Code.prec (negativeAt neg) (.comp (.comp pos .left) .left)).evaln
      (ceiling-1) (Nat.pair x 0)).bind
      (fun a => (Code.comp (.comp pos .left) .left).evaln ceiling (Nat.pair x (Nat.pair 0 a))) = _
    rw [base, Option.bind_some, successor]

private theorem routeActual {x b : Nat} {p z u : Scalar} (hx : B 768 x) (hb : b ≤ 1)
    (test : Hit ceiling p x) (val : Scalar.value p x = b) :
    (Scalar.code (branch p z u)).evaln ceiling x =
      (if b = 0 then Scalar.code z else Scalar.code u).evaln ceiling x := by
  have fit := Roadmap45.IndexedWindow.Bounded.big enoughCap (grow hx (by decide))
  have tested := chain test (val.symm ▸ flagHit enoughCap (small (by decide) hb))
  have pval : Scalar.value (comp positive p) x = b := by
    simp only [comp, positive, val]
    rcases (show b = 0 ∨ b = 1 by omega) with rfl|rfl <;> decide
  have ready := tested.trans (congrArg some pval)
  have args : (Code.pair .id (.comp (Scalar.code positive) (Scalar.code p))).evaln ceiling x =
      some (Nat.pair x b) := evaln_pair_at _ _ _ _ _ (id_at x fit) ready
  change (Code.comp (select (Scalar.code u) (Scalar.code z))
    (.pair .id (.comp (Scalar.code positive) (Scalar.code p)))).evaln ceiling x = _
  rw [evaln_comp_frame, args, Option.bind_some]
  exact selectAt hx hb _ _

private theorem oneEqual {x : Nat} (fit : x < ceiling) (read : Hit ceiling (comp phase arg) x)
    (value : Scalar.value (comp phase arg) x = 1) :
    Hit ceiling (comp equalFlag (pair (comp phase arg) (lit 1))) x := by
  have checker : Hit ceiling (choose (comp fst inc) (lit 1) (lit 0)) (Nat.pair 1 1) := by
    have smallInput : B 1024 (Nat.pair 1 1) := by unfold B; decide +kernel
    have ff := Roadmap45.IndexedWindow.Bounded.big enoughCap smallInput
    have ff' : Nat.pair 1 1 + 1 < ceiling := by decide +kernel
    exact Roadmap45.IndexedWindow.Bounded.tinyChoice enoughCap smallInput
      (chain (i ff) (f ff')) (by unfold B; decide +kernel) 1 0 le_rfl (by decide)
  apply chain (both read (constHit fit (n:=1) (by decide +kernel)))
  simp only [pair, value, lit]
  exact checker

private theorem finishClosed {n stack : Nat}
    (bounds : B 768 (Nat.pair n (state 1 [] stack))) :
    (Scalar.code finish).evaln ceiling (Nat.pair n (state 1 [] stack)) = some stack := by
  let x := Nat.pair n (state 1 [] stack)
  have fit := Roadmap45.IndexedWindow.Bounded.big enoughCap (grow bounds (by decide))
  have phase1 : Scalar.value (comp phase arg) x = 1 := by
    simp only [comp, arg, id_eq, phase, fst, snd, state, x, Nat.unpair_pair]
  have phasePath : Hit ceiling (comp phase arg) x :=
    chain (idHit fit) (left (s fit) (subR fit))
  have bufferPath : Hit ceiling buffer x := left (right (s fit) (subR fit)) (subR (subR fit))
  have sizePath : Hit ceiling length x := left bufferPath (subL (subR (subR fit)))
  have stackPath : Hit ceiling D5.S0.Rewriting.P4WideElimFrame.closed x := right (right (s fit) (subR fit)) (subR (subR fit))
  have noPending : Scalar.value length x = 0 := by
    simp only [length, buffer, comp, fst, snd, state, x, Nat.unpair_pair, bitCode, List.length_nil]
  have stackExact : Scalar.value D5.S0.Rewriting.P4WideElimFrame.closed x = stack := by
    simp only [D5.S0.Rewriting.P4WideElimFrame.closed, comp, snd, state, x, Nat.unpair_pair]
  have rightBranch : Scalar.value (comp equalFlag (pair (comp phase arg) (lit 1))) x = 1 := by
    simp only [comp, pair, lit, phase, fst, snd, arg, id_eq, state, x, Nat.unpair_pair, equalFlag_value, ite_true]
  change (Scalar.code (branch (comp equalFlag (pair (comp phase arg) (lit 1))) (lit 0)
    (branch length D5.S0.Rewriting.P4WideElimFrame.closed (lit 0)))).evaln ceiling x = _
  rw [routeActual bounds le_rfl (oneEqual fit phasePath phase1) rightBranch,
    ite_eq_right one_ne_zero, routeActual bounds (by decide) sizePath noPending, ite_eq_left rfl]
  exact stackPath.trans (congrArg some stackExact)

theorem readerAfterScan
    (scanned : (Scalar.code (scan 0 80)).evaln ceiling scanInput = some materialEnd) :
    P4BoundedOrderedFields.reader.evaln ceiling raw = some orderedStack := by
  rw [readerAfterBoot, scanned, Option.bind_some]
  exact finishClosed (by unfold B; decide +kernel)

theorem widthAfterScanAndBuild
    (scanned : (Scalar.code (scan 0 80)).evaln ceiling scanInput = some materialEnd)
    (built : (Scalar.code buildFast).evaln ceiling contextBuildInput = some contextFrame) :
    ContextWidthRepair.widthCode.evaln ceiling raw = some 38 :=
  widthAfterReaderAndBuild (readerAfterScan scanned) built

#print axioms scanSemanticAtInput
#print axioms readerAfterScan
#print axioms contextAfterReader
#print axioms widthAfterScanAndBuild

end Roadmap45.PositiveFrontCapacity
