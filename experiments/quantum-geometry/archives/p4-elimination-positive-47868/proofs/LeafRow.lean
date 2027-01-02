import LeafWideDispatch

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192
set_option maxHeartbeats 450000
namespace Roadmap45.RelativeRuleBudget

open D5.S0.Rewriting
open TypedSK (Ty)
open P4PreparedEliminationRoot (rows A)
open Nat.Partrec (Code)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open GuardBounds (cap)
open P4Radix.LoadCheck (Hit B f i s idHit constHit both chain ok)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd comp pair lit inc arg
  add add_value repeatStep dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private cons from TypeFieldSequence
open private ranked from FactoredRules
open private P4ShallowOrdinal.scalar from ShallowOrdinal
open private lessFlag lessFlag_value from PairBoundaryCode
open private multiply powerOfTwo power_value from BitmapRoundCode
open private advance P4ShallowRuleRow.cursor advance_empty advance_cons initial fixedScan fixed_value
  P4ShallowRuleRow.run fitsFixed countInput P4ShallowRuleRow.data
  current remaining P4ShallowRuleRow.next P4ShallowRuleRow.table target tailState
  width radix countAndPayload payloadState weight ordinal rank arrow P4ShallowRuleRow.intro
  selected selectedTag selectedBranch goalWidth payload produce run_value produce_value from ShallowRuleRow
open private evaln_comp_at from GuardBounds
open private D5.S0.Rewriting.P4TwoRoundReport.relativeRule from TwoRoundReport

def domainType (j : Nat) := (rows[j]?).getD A
def rankInput (j : Nat) := Nat.pair table (Nat.pair (ast (.arr (domainType j) A)) 3)
def rankResult (j : Nat) := ([2,3,0] : List Nat)[j]?.getD 0
def accum (j : Nat) := ([0,2,26,26] : List Nat)[j]?.getD 26
def rowState (j : Nat) := P4ShallowRuleRow.cursor rows (rows.drop j) A (accum j) (8^j)
def rowStage (j : Nat) := rowState (min j 3)

local macro "projection" : tactic =>
  `(tactic| exact (Read.hit (by repeat' first | apply Read.left | apply Read.right | apply Read.along)
    (by assumption)).1)

private theorem row_stage_room (j : Nat) (hj : j ≤ 3) : B 1500 (rowState j) := by
  interval_cases j <;> unfold B <;> decide +kernel

private theorem row_stage_tail (j : Nat) (positive : 1 ≤ j) (hj : j ≤ 3) : B 900 (rowState j) := by
  interval_cases j <;> unfold B <;> decide +kernel

private theorem row_stage_value (j : Nat) (hj : j < 3) :
    Scalar.value advance (rowState j) = rowState (j+1) := by
  interval_cases j
  · change Scalar.value advance (P4ShallowRuleRow.cursor rows (_ :: _) A 0 1) = _
    rw [advance_cons]
    decide +kernel
  · change Scalar.value advance (P4ShallowRuleRow.cursor rows (_ :: _) A 2 8) = _
    rw [advance_cons]
    decide +kernel
  · change Scalar.value advance (P4ShallowRuleRow.cursor rows (_ :: _) A 26 64) = _
    rw [advance_cons]
    decide +kernel

private theorem initial_hit : Hit cap initial rowScanArgs := by
  have fit : rowScanArgs < cap := by decide +kernel
  have fromA : Hit cap (comp fst snd) rowScanArgs := by projection
  have count : Hit cap (comp snd snd) rowScanArgs := by projection
  exact both (f fit) (both (f fit) (both fromA (both count
    (both (constHit (n:=0) fit (by decide +kernel)) (constHit (n:=1) fit (by decide +kernel))))))

private theorem initial_value : Scalar.value initial rowScanArgs = rowState 0 := by decide +kernel

private theorem advance_live (j : Nat) (hj : j < 3)
    (r : P4ShallowOrdinal.code.evaln cap (rankInput j) = some (rankResult j)) :
    Hit cap advance (rowState j) := by
  let x := rowState j
  have fit : x < cap := ok (row_stage_room j (by omega)) (by decide +kernel)
  have lim : B 2048 x := P4Radix.LoadCheck.grow (row_stage_room j (by omega)) (by decide)
  have test : Hit cap remaining x := by unfold remaining; projection
  have flagSmall : B 512 (Scalar.value remaining x) := by
    dsimp only [x]; interval_cases j <;> unfold B <;> decide +kernel
  have flagOn : Scalar.value remaining x ≠ 0 := by
    dsimp only [x]; interval_cases j <;> decide +kernel
  unfold advance
  apply dispatch_wide_active lim test flagSmall flagOn
  ·
    have nextHit : Hit cap P4ShallowRuleRow.next x := by
      unfold P4ShallowRuleRow.next remaining
      projection
    have targetHit : Hit cap target x := by unfold target tailState; projection
    have countHit : Hit cap width x := by unfold width countAndPayload tailState; projection
    have valueHit : Hit cap P4ShallowRuleRow.data x := by
      unfold P4ShallowRuleRow.data payloadState countAndPayload tailState; projection
    have weightHit : Hit cap weight x := by
      unfold weight payloadState countAndPayload tailState; projection
    have currentHit : Hit cap current x := by unfold current remaining; projection
    have arrowHit : Hit cap (comp arrow (pair current target)) x := by
      apply chain (both currentHit targetHit)
      have check : Scalar.value (pair current target) x < cap := by
        dsimp only [x]
        interval_cases j <;> decide +kernel
      exact both (constHit (n:=1) check (by decide +kernel)) (idHit check)
    have callHit := both (f fit) (both arrowHit countHit)
    have callValue : Scalar.value (pair fst (pair (comp arrow (pair current target)) width)) x =
        rankInput j := by dsimp only [x]; interval_cases j <;> decide +kernel
    have orderFound : (Scalar.code ordinal).evaln cap x = some (rankResult j) :=
      evaln_comp_at _ _ _ _ _ (eval_hit callHit callValue) r
    obtain ⟨ord, ordValue⟩ := hit_value_of_eq orderFound
    have powV : Scalar.value weight x = 8^j := by
      dsimp only [x]
      interval_cases j <;> decide +kernel
    have countV : Scalar.value width x = 3 := by
      dsimp only [x]
      interval_cases j <;> decide +kernel
    have radixHit : Hit cap radix x := by
      apply chain countHit
      rw [countV]
      exact power_at (by decide +kernel) (by decide)
    have mulA : Hit cap (comp multiply (pair weight ordinal)) x := by
      apply chain (both weightHit ord)
      simp only [pair, powV, ordValue]
      have small : rankResult j ≤ 3 := by interval_cases j <;> decide
      apply multiply_at (by unfold cap; omega)
      all_goals interval_cases j <;> decide +kernel
    have mulB : Hit cap (comp multiply (pair weight radix)) x := by
      apply chain (both weightHit radixHit)
      simp only [pair, powV, radix, comp, power_value, countV]
      apply multiply_at (by decide +kernel)
      all_goals interval_cases j <;> decide +kernel
    have sum : Hit cap (add P4ShallowRuleRow.data (comp multiply (pair weight ordinal))) x := by
      apply add_at (by decide +kernel) valueHit mulA
      · dsimp only [x]; interval_cases j <;> decide +kernel
      · change (Scalar.value (pair weight ordinal) x).unpair.1 *
          (Scalar.value (pair weight ordinal) x).unpair.2 ≤ 4096
        simp only [pair, powV, ordValue, Nat.unpair_pair]
        interval_cases j <;> decide +kernel
    exact both (f fit) (both nextHit (both targetHit (both countHit (both sum mulB))))
  · have size := row_stage_tail (j+1) (by omega) (by omega)
    rw [← row_stage_value j hj] at size
    unfold advance at size
    rwa [dispatch_value, ite_eq_right flagOn] at size

private theorem advance_done : Hit cap advance (rowState 3) := by
  let x := rowState 3
  have w := row_stage_tail 3 (by decide) le_rfl
  have fit : x < cap := ok w (by decide +kernel)
  have b : B 1024 x := P4Radix.LoadCheck.grow w (by decide)
  have t : Hit cap remaining x := by unfold remaining; projection
  have z : Scalar.value remaining x = 0 := by decide +kernel
  unfold advance
  exact ReportRoute.dispatch_at (by decide +kernel) b t (by rw [z]; unfold B; decide)
    (fun _ => ⟨idHit fit, by simpa only [arg, id_eq] using w⟩)
    (fun q => False.elim (q z))

private theorem step_value (j : Nat) : Scalar.value advance (rowStage j) = rowStage (j+1) := by
  by_cases h : j < 3
  · unfold rowStage
    rw [Nat.min_eq_left (by omega : j ≤ 3), Nat.min_eq_left (by omega : j+1 ≤ 3)]
    exact row_stage_value j h
  · unfold rowStage
    rw [Nat.min_eq_right (by omega : 3 ≤ j), Nat.min_eq_right (by omega : 3 ≤ j+1)]
    exact advance_empty rows A (accum 3) (8^3)

private theorem fixed_at (n : Nat)
    (rankedAt : ∀ j < 3, P4ShallowOrdinal.code.evaln cap (rankInput j) = some (rankResult j)) :
    Hit cap (fixedScan advance n) (rowState 0) ∧
      Scalar.value (fixedScan advance n) (rowState 0) = rowStage n := by
  induction n with
  | zero =>
    exact ⟨idHit (ok (row_stage_room 0 (by decide)) (by decide +kernel)), rfl⟩
  | succ n ih =>
    obtain ⟨prior, eq⟩ := ih
    refine ⟨chain prior ?_, ?_⟩
    · rw [eq]
      by_cases h : n < 3
      · rw [rowStage, Nat.min_eq_left (by omega : n ≤ 3)]
        exact advance_live n h (rankedAt n h)
      · rw [rowStage, Nat.min_eq_right (by omega : 3 ≤ n)]
        exact advance_done
    · change Scalar.value advance (Scalar.value (fixedScan advance n) (rowState 0)) = _
      rw [eq, step_value]

theorem row_scan_of_rank
    (rankedAt : ∀ j < 3, P4ShallowOrdinal.code.evaln cap (rankInput j) = some (rankResult j)) :
    Hit cap P4ShallowRuleRow.run rowScanArgs := by
  have fit : rowScanArgs < cap := by decide +kernel
  have room : B 1024 rowScanArgs := by unfold B; decide +kernel
  have second : Hit cap countInput rowScanArgs := by unfold countInput; projection
  have test : Hit cap fitsFixed rowScanArgs := by
    apply chain (both second (constHit (n:=9) fit (by decide +kernel)))
    have eq : Scalar.value (pair countInput (lit 9)) rowScanArgs = Nat.pair 3 9 := by decide +kernel
    rw [eq]
    exact IndexedWindow.Bounded.lessHit (by decide +kernel : 2^2049 ≤ cap)
      (by decide : 3 < 2^24) (by decide : 9 < 2^24)
  have testVal : Scalar.value fitsFixed rowScanArgs = 1 := by decide +kernel
  have fixed := (fixed_at 8 rankedAt).1
  have path : Hit cap (comp (fixedScan advance 8) initial) rowScanArgs :=
    chain initial_hit (by rw [initial_value]; exact fixed)
  have carry : Scalar.value (comp (fixedScan advance 8) initial) rowScanArgs = rowState 3 := by
    simp only [comp, initial_value, (fixed_at 8 rankedAt).2]
    rfl
  let compute := dispatch fitsFixed
    (comp (repeatStep advance) (pair initial countInput))
    (comp (fixedScan advance 8) initial)
  have h : Hit cap compute rowScanArgs :=
    ReportRoute.dispatch_at (by decide +kernel) room test (by rw [testVal]; unfold B; decide)
      (fun n => False.elim (by omega))
      (fun _ => ⟨path, by rw [carry]; exact row_stage_tail 3 (by decide) le_rfl⟩)
  apply chain h
  have v : Scalar.value compute rowScanArgs = rowState 3 := by
    dsimp only [compute]
    rw [dispatch_value, testVal, ite_eq_right (by decide : (1:Nat) ≠ 0), carry]
  rw [v]
  have fit : rowState 3 < cap := ok (row_stage_room 3 le_rfl) (by decide +kernel)
  unfold P4ShallowRuleRow.data payloadState countAndPayload tailState
  projection

#print axioms row_scan_of_rank

private theorem appears_zero : Hit cap P4ShallowRuleRow.intro rowScanArgs := by
  have full : rowScanArgs < cap := by decide +kernel
  have fit : B 1024 rowScanArgs := by unfold B; decide +kernel
  have tag : Hit cap selectedTag rowScanArgs := by
    unfold selectedTag selected
    projection
  have tagValue : Scalar.value selectedTag rowScanArgs = 0 := by decide +kernel
  unfold P4ShallowRuleRow.intro
  exact ReportRoute.dispatch_at (by decide +kernel) fit tag
    (by rw [tagValue]; unfold B; decide)
    (fun _ => ⟨constHit full (Nat.two_pow_pos _), by change 0 < 2^900; decide⟩)
    (fun h => False.elim (h tagValue))

private theorem row_value : Scalar.value P4ShallowRuleRow.run rowScanArgs = 26 := by
  rw [show rowScanArgs = Nat.pair (pack rows) (Nat.pair (ast A) rows.length) from rfl,
    run_value]
  decide +kernel

theorem row_produce_of_rank
    (rankedAt : ∀ j < 3, P4ShallowOrdinal.code.evaln cap (rankInput j) = some (rankResult j)) :
    (Scalar.code produce).evaln cap rowScanArgs = some rowWire := by
  have fuel : 2^2049 ≤ cap := by decide +kernel
  have fits : rowScanArgs < cap := by decide +kernel
  have w : Hit cap goalWidth rowScanArgs := by unfold goalWidth; projection
  have wid : Scalar.value goalWidth rowScanArgs = 3 := by decide +kernel
  have w' := chain w (i (by rw [wid]; decide +kernel))
  have w'' := chain w' (i (by simp only [comp, inc, wid]; decide +kernel))
  have baseHit : Hit cap (comp powerOfTwo goalWidth) rowScanArgs :=
    chain w (by rw [wid]; exact power_at (by decide +kernel) (by decide))
  have baseV : Scalar.value (comp powerOfTwo goalWidth) rowScanArgs = 8 := by
    simp only [comp, power_value, wid]; rfl
  have inV : Scalar.value P4ShallowRuleRow.intro rowScanArgs = 0 := by decide +kernel
  have smallIn : Scalar.value P4ShallowRuleRow.intro rowScanArgs < cap := by rw [inV]; decide +kernel
  have inF := chain appears_zero (f smallIn)
  have inS := chain appears_zero (s smallIn)
  have inFV : Scalar.value (comp fst P4ShallowRuleRow.intro) rowScanArgs = 0 := by
    simp only [comp, fst, inV]; decide +kernel
  have inSV : Scalar.value (comp snd P4ShallowRuleRow.intro) rowScanArgs = 0 := by
    simp only [comp, snd, inV]; decide +kernel
  let base := comp powerOfTwo goalWidth
  let first := comp multiply (pair P4ShallowRuleRow.run base)
  have firstHit : Hit cap first rowScanArgs := by
    apply chain (both (row_scan_of_rank rankedAt) baseHit)
    simp only [pair, row_value, baseV]
    exact multiply_at (by decide +kernel) (by decide) (by decide) (by decide)
  have firstV : Scalar.value first rowScanArgs = 208 := by
    simp only [first, comp, pair, row_value, multiply, Nat.unpair_pair]; decide +kernel
  let sum := add (comp snd P4ShallowRuleRow.intro) first
  have sumHit : Hit cap sum rowScanArgs := add_at fuel inS firstHit
    (by rw [inSV]; decide) (by rw [firstV]; decide)
  have sumV : Scalar.value sum rowScanArgs = 208 := by
    simp only [sum, add_value, inSV, firstV, Nat.zero_add]
  let twice := comp multiply (pair sum base)
  have twiceHit : Hit cap twice rowScanArgs := by
    apply chain (both sumHit baseHit)
    simp only [pair, sumV, baseV]
    exact multiply_at (by decide +kernel) (by decide) (by decide) (by decide)
  have twiceV : Scalar.value twice rowScanArgs = 1664 := by
    simp only [twice, comp, pair, sumV, multiply, Nat.unpair_pair]; decide +kernel
  have yn : Hit cap payload rowScanArgs := add_at fuel inF twiceHit
    (by rw [inFV]; decide) (by rw [twiceV]; decide)
  have out : Hit cap produce rowScanArgs := both (both w w'') yn
  exact eval_hit out (by
    exact produce_value rows A)

theorem relative_from_rank
    (rankedAt : ∀ j < 3, P4ShallowOrdinal.code.evaln cap (rankInput j) = some (rankResult j)) :
    D5.S0.Rewriting.P4TwoRoundReport.relativeRule.evaln cap ReportRoute.rootWorld = some 4 :=
  relative_from_row (row_produce_of_rank rankedAt)

#print axioms row_produce_of_rank
#print axioms relative_from_rank

end Roadmap45.RelativeRuleBudget
