import ScanIngressCapacity

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.PositiveFrontCapacity

open Nat.Partrec (Code)
open D5.S0.Rewriting D5.S0.Rewriting.P4Radix P4Radix.LoadCheck
open P4PreparedEliminationRoot (raw)
open P4Radix.ImportWord (word)
open TypedSKCodec (Bits)
open TypedSKValueCodec (bitCode)
open P4Radix.Checker.Wide (evaln_comp_frame)
open Roadmap45.IndexedWindow.Bounded (big enough tinyChoice)
local notation "ceiling" => Roadmap45.GuardBounds.cap
open private Scalar Scalar.code Scalar.value fst snd arg positive lit comp pair inc add add_value repeatStep
  from D5.S0.Rewriting.TypedSKRunCode
open private equalFlag equalFlag_value lessFlag lessFlag_value from PairBoundaryCode
open private action phase length buffer visit scan closedNext close writeField payload delimiter
  needsPayload state accepts_digit accepts_stop accepts_next numeralBit env visit_inside
  from WideElimFrame
open private D5.S0.Rewriting.P4WideElimFrame.closed from WideElimFrame
open private D5.S0.Rewriting.P4WideElimFrame.append from WideElimFrame
open private branch from AtomSingleTest
open private goalBits originalLen originalData from ContextWidthCapacity
open private flagGate firstShell visitGate nextDelimiter from ScanIngressCapacity
open private compareAdmissible enoughCap powerHit from PositiveFrontCapacity
open private powerAt power_at from GoalFieldGuarded
open private capLow from Loop
open private bitsValue_bound from D5.S0.Rewriting.TypedSKValueCodec
open private selectAt from ContextWidthCapacity
open private evaln_pair_at from GuardBounds
open private id_at from LoadedCap
open private select from UnifiedDispatch

private theorem calcAdd {k : Nat} (room : 2^2049 ≤ k) {a b : Nat}
    (ha : a < 2^24) (hb : b < 2^24) :
    Hit k (repeatStep inc) (Nat.pair a b) := by
  have mem : ∀ k' : Nat, 2^2048+b ≤ k' → Hit k' (repeatStep inc) (Nat.pair a b) := by
    induction b with
    | zero =>
      intro k' hk
      have fit : a < k' := by omega
      have w : B 48 (Nat.pair a 0) := bound ha (b0 24)
      have full : Nat.pair a 0 < k' := ok w (capLow (by omega) _ (by decide))
      cases k' with
      | zero => omega
      | succ k' =>
        simp only [Hit, repeatStep, Code.evaln.eq_8, Nat.lt_succ_iff.mp full, Nat.unpaired, Nat.unpair_pair,
          Option.bind_eq_bind, Function.iterate_zero_apply]
        exact idHit fit
    | succ b ih =>
      intro k' hk
      have inner : b < 2^24 := by omega
      have w : B 48 (Nat.pair a (b+1)) := bound ha hb
      have full : Nat.pair a (b+1) < k' := ok w (capLow (by omega) _ (by decide))
      have step : ((Scalar.value inc)^[b]) a = a + b := by
        have u (j : Nat) : ((Scalar.value inc)^[j]) a = a + j := by
          induction j with
          | zero => rfl
          | succ j ih => rw [Function.iterate_succ_apply', ih]; rfl
        exact u b
      have mid : B 25 (((Scalar.value inc)^[b]) a) := by rw [step]; unfold B; omega
      have boxed : B 50 (Nat.pair b (((Scalar.value inc)^[b]) a)) :=
        bound (grow inner (by decide)) mid
      have whole : B 100 (Nat.pair a (Nat.pair b (((Scalar.value inc)^[b]) a))) :=
        bound (grow ha (by decide)) boxed
      cases k' with
      | zero => omega
      | succ k' =>
        have lo := ih inner k' (by omega)
        have c1 : Nat.pair b (((Scalar.value inc)^[b]) a) ≤ k' :=
          Nat.lt_succ_iff.mp (ok boxed (capLow (by omega) _ (by decide)))
        have c2 : Nat.pair a (Nat.pair b (((Scalar.value inc)^[b]) a)) ≤ k' :=
          Nat.lt_succ_iff.mp (ok whole (capLow (by omega) _ (by decide)))
        simp only [Hit, repeatStep, Code.evaln.eq_8, Nat.lt_succ_iff.mp full, Nat.unpaired,
          Nat.unpair_pair, Option.bind_eq_bind, Function.iterate_succ_apply']
        change (Code.evaln k' _ (Nat.pair a b)).bind _ = _
        simp only [Hit, repeatStep, Nat.unpair_pair] at lo
        rw [lo]
        simp [Code.evaln.eq_7, Code.evaln.eq_5, c1, c2]
        exact i (ok mid (capLow (by omega) _ (by decide)))
  exact mem k (by rw [pow_succ] at room; omega)

private theorem addSmall {k x : Nat} {p q : Scalar} (h : enough k)
    (pRun : Hit k p x) (qRun : Hit k q x)
    (pFit : Scalar.value p x < 2^24) (qFit : Scalar.value q x < 2^24) :
    Hit k (add p q) x := chain (both pRun qRun) (calcAdd h pFit qFit)

private theorem powerValue {x n d : Nat} {s : Scalar} (h : Scalar.value s x = n) (room : n < 0+2^d) :
    Scalar.value (comp (powerAt d 0) s) x = 2^n := by
  change Scalar.value (powerAt d 0) (Scalar.value s x) = _
  rw [h]
  exact power_at d 0 n (Nat.zero_le _) room

private theorem writeDigitAction {b code : Nat} (hb : b ≤ 1) (n : Nat) (hn : n < 20)
    (v : Nat) (hv : v < 2^20) (wire : code = Nat.pair b (Nat.pair n v)) :
    Hit ceiling writeField code := by
  subst code
  let x := Nat.pair b (Nat.pair n v)
  let count := comp fst snd
  let prior := comp snd snd
  let power := comp (powerAt 5 0) count
  have hx : B 768 x := bound (small (p:=384) (by decide) hb)
    (grow (q:=384) (bound (p:=20) (hn.trans (by decide)) hv) (by decide))
  have full := big enoughCap (grow hx (by decide))
  have cHit : Hit ceiling count x := left (s full) (subR full)
  have vHit : Hit ceiling prior x := right (s full) (subR full)
  have cEq : Scalar.value count x = n := by simp only [x, count, comp, fst, snd, Nat.unpair_pair]
  have vEq : Scalar.value prior x = v := by simp only [x, prior, comp, snd, Nat.unpair_pair]
  have powerEq : Scalar.value power x = 2^n := powerValue (d:=5) cEq (hn.trans (by decide : 20 < 0+2^5))
  have forPower : Hit ceiling (powerAt 5 0) n :=
    powerHit enoughCap 5 0 n (by decide) (hn.trans (by decide)) (Nat.zero_le _) (hn.trans (by decide))
  have pHit : Hit ceiling power x := chain cHit (Eq.mpr (congrArg (Hit ceiling (powerAt 5 0)) cEq) forPower)
  have sum : Hit ceiling (add power prior) x :=
    addSmall enoughCap pHit vHit (by rw [powerEq]; exact Nat.pow_lt_pow_right (by decide) (by omega))
      (by rw [vEq]; exact hv.trans (by decide))
  have first : Hit ceiling fst x := f full
  have value : Scalar.value fst x = b := by simp only [x, fst, Nat.unpair_pair]
  have next : Hit ceiling (comp inc count) x := chain cHit (i (by rw [cEq]; exact hn.trans (by decide +kernel)))
  refine both next (flagGate hx hb first value ?_)
  by_cases zero : b = 0
  · simpa only [ite_eq_left zero] using vHit
  · simpa only [ite_eq_right zero] using sum

private theorem atomEquality {a b : Nat} (ha : a < 4) (hb : b < 4) :
    Hit ceiling equalFlag (Nat.pair a b) := by
  have init : B 4 (Nat.pair a b) := bound (p:=2) ha hb
  have smallInput : B 1024 (Nat.pair a b) := grow init (by decide)
  have full := big enoughCap smallInput
  have after : Nat.pair a b + 1 < ceiling := by
    unfold B at init
    have many : 16 < ceiling := by decide +kernel
    omega
  have flag : B 512 (Scalar.value (comp fst inc) (Nat.pair a b)) := by
    change (Nat.pair a b+1).unpair.1 < 2^512
    have l := Nat.unpair_left_le (Nat.pair a b + 1)
    unfold B at init
    omega
  exact tinyChoice enoughCap smallInput (chain (i full) (f after)) flag 1 0 le_rfl (by decide)

theorem readPayload {b : Bool} (prior : Bits) (stack : Nat) (small : prior.length < 20)
    (room : B 768 (Nat.pair b.toNat (state 2 prior stack))) :
    Hit ceiling action (Nat.pair b.toNat (state 2 prior stack)) := by
  let x := Nat.pair b.toNat (state 2 prior stack)
  have bitFit : b.toNat ≤ 1 := by cases b <;> decide
  have full := big enoughCap (grow room (by decide))
  have readPhase : Hit ceiling phase x := left (s full) (subR full)
  have buf : Hit ceiling buffer x := left (right (s full) (subR full)) (subR (subR full))
  have closed : Hit ceiling D5.S0.Rewriting.P4WideElimFrame.closed x :=
    right (right (s full) (subR full)) (subR (subR full))
  have lengthHit : Hit ceiling length x := left buf (subL (subR (subR full)))
  have width : Scalar.value length x = prior.length := by
    simp only [length, buffer, comp, fst, snd, state, x, Nat.unpair_pair, bitCode]
  have inside : Hit ceiling (comp lessFlag (pair length (lit 20))) x := by
    apply chain (both lengthHit (constHit full (n:=20) (by decide +kernel)))
    simp only [pair, lit, width]
    exact compareAdmissible enoughCap (small.trans (by decide)) (by unfold B; decide)
  have payloadTrue : Scalar.value (comp lessFlag (pair length (lit 20))) x = 1 := by
    simp only [comp, pair, lit, width, lessFlag_value, small, ite_true]
  have actual : Scalar.value (pair fst buffer) x =
      Nat.pair b.toNat (Nat.pair prior.length (Lax51Proofs.RamToTM.bitsValue prior)) := by
    simp only [x, state, buffer, bitCode, pair, comp, fst, snd, Nat.unpair_pair]
  have limit : Lax51Proofs.RamToTM.bitsValue prior < 2^20 :=
    (by
      exact (bitsValue_bound prior).trans_le (Nat.pow_le_pow_right (by decide) (by omega)))
  have write := writeDigitAction bitFit _ small _ limit actual
  have pass := both (constHit full (n:=1) (by decide +kernel))
    (both (chain (both (f full) buf) write) closed)
  have gotPayload : Hit ceiling payload x :=
    flagGate room le_rfl inside payloadTrue
      (by simpa only [one_ne_zero, ite_false] using (show Hit ceiling D5.S0.Rewriting.P4WideElimFrame.append x from pass))
  have phaseExact : Scalar.value phase x = 2 := by
    simp only [phase, comp, fst, snd, x, state, Nat.unpair_pair]
  have middle : Hit ceiling (comp equalFlag (pair phase (lit 1))) x := by
    apply chain (both readPhase (constHit full (n:=1) (by decide +kernel)))
    simp only [pair, lit, phaseExact]
    exact atomEquality (by decide) (by decide)
  have cancel : Scalar.value (comp equalFlag (pair phase (lit 1))) x = 0 := by
    simp only [comp, pair, lit, phaseExact, equalFlag_value]
    decide
  have second : Hit ceiling (branch (comp equalFlag (pair phase (lit 1))) payload delimiter) x :=
    flagGate room (by decide) middle cancel (by simpa using gotPayload)
  have phaseFlag : Hit ceiling (comp positive phase) x := by
    exact chain readPhase (phaseExact.symm ▸ flagHit enoughCap (by unfold B; decide))
  -- The scanner's phase test is nonzero. Its selected action is the
  -- exact phase-2 payload path.
  have phaseFlagVal : Scalar.value phase x ≠ 0 := by rw [phaseExact]; decide
  have tested : Hit ceiling action x := by
    have flagOne : Scalar.value (comp positive phase) x = 1 := by simp only [comp, positive, phaseFlagVal, ite_false]
    have args : (Code.pair .id (.comp (Scalar.code positive) (Scalar.code phase))).evaln ceiling x = some (Nat.pair x 1) :=
      evaln_pair_at _ _ _ _ _ (id_at _ full) (phaseFlag.trans (congrArg some flagOne))
    change (Code.comp (select (Scalar.code (branch (comp equalFlag (pair phase (lit 1))) payload delimiter)) (Scalar.code (lit 0))) (.pair .id (.comp (Scalar.code positive) (Scalar.code phase)))).evaln ceiling x = _
    rw [evaln_comp_frame, args, Option.bind_some, selectAt room le_rfl, ite_eq_right one_ne_zero]
    exact second.trans (congrArg some (by simp only [action, branch, phaseFlagVal, ite_false]))
  exact tested

open private finish numeral_bit from WideElimFrame
open private buildFast from FastContextJoin
open private finishClosed from ContextWidthCapacity

def secondScanFrame : Nat := Nat.pair (env goalBits) (state 1 [true] 0)

theorem secondVisit :
    (Scalar.code (visit 1)).evaln ceiling firstScanFrame = some secondScanFrame := by
  have fit : Lax51Proofs.RamToTM.bitsValue goalBits < P4Radix.ImportWord.limit 7 := by rw [originalData]; decide +kernel
  have letter : Scalar.value (numeralBit 1) firstScanFrame = 1 := by
    have rawOne : Scalar.value (numeralBit 1)
        (Nat.pair (Nat.pair 75 (word 7 raw.unpair.2)) (state 2 [] 0)) = 1 := by decide +kernel
    rw [show firstScanFrame = Nat.pair (env goalBits) (state 2 [] 0) from rfl,
      show env goalBits = Nat.pair 75 (word 7 raw.unpair.2) from by simp only [env, originalLen, originalData]]
    exact rawOne
  have right : firstScanFrame.unpair.2 = state 2 [] 0 := by simp only [firstScanFrame, Nat.unpair_pair]
  have caseHit : Hit ceiling action (Nat.pair (Scalar.value (numeralBit 1) firstScanFrame) firstScanFrame.unpair.2) := by
    rw [letter, right]
    exact readPayload (b:=true) [] 0 (by decide) (by unfold B; decide +kernel)
  have bnd : B 768 firstScanFrame := by
    change Nat.pair (env goalBits) (state 2 [] 0) < 2^768
    rw [env, originalLen, originalData]
    decide +kernel
  have rawWidth : firstScanFrame.unpair.1.unpair.1 = 75 := by
    simp only [firstScanFrame, env, Nat.unpair_pair, originalLen]
  have run := visitGate (x:=firstScanFrame) (i:=1) bnd (by decide)
    (by rw [rawWidth]; decide) (by rw [rawWidth]; decide) caseHit
  have actualBit : (goalBits.getD 1 false).toNat = 1 :=
    (numeral_bit goalBits 1 (state 2 [] 0) fit).symm.trans letter
  have value : Scalar.value (visit 1) firstScanFrame = secondScanFrame := by
    have idx : 1 < goalBits.length := by rw [originalLen]; decide
    rw [firstScanFrame, visit_inside goalBits 1 (state 2 [] 0) idx fit, actualBit]
    exact congrArg (Nat.pair (env goalBits)) (accepts_digit [] 0 true (by decide))
  exact run.trans (congrArg some value)

theorem readerAfterTwoVisits :
    P4BoundedOrderedFields.reader.evaln ceiling raw =
      ((Scalar.code (scan 2 78)).evaln ceiling secondScanFrame).bind ((Scalar.code finish).evaln ceiling) := by
  rw [readerAfterFirstVisit]
  change ((Code.comp (Scalar.code (scan 2 78)) (Scalar.code (visit 1))).evaln ceiling firstScanFrame).bind _ = _
  rw [evaln_comp_frame, secondVisit, Option.bind_some]

/-- Actual consumption by the original positive preparation. Width is supplied
by the original projected frame once the remaining scanner and builder succeed. -/
theorem prepareAfterScanAndBuild (reportRest replay : Code)
    (report : reportRest.evaln ceiling raw = some GuardBounds.reportArg.unpair.2)
    (fromReport : FastFromReport.fromReport.evaln ceiling GuardBounds.reportArg = some GuardBounds.subject)
    (scanRest : (Scalar.code (scan 2 78)).evaln ceiling secondScanFrame = some materialEnd)
    (built : (Scalar.code buildFast).evaln ceiling contextBuildInput = some contextFrame)
    (receipt : replay.evaln ceiling GuardBounds.subject = some GuardBounds.replayReceipt) :
    (GuardBounds.prepare reportRest replay).evaln ceiling raw = some GuardBounds.physical := by
  have parsed : P4BoundedOrderedFields.reader.evaln ceiling raw = some orderedStack := by
    rw [readerAfterTwoVisits, scanRest, Option.bind_some]
    exact finishClosed (by unfold B; decide +kernel)
  exact GuardBounds.prepare_exact reportRest replay report fromReport (widthAfterReaderAndBuild parsed built) receipt

#print axioms readPayload
#print axioms secondVisit
#print axioms readerAfterTwoVisits
#print axioms prepareAfterScanAndBuild

end Roadmap45.PositiveFrontCapacity
