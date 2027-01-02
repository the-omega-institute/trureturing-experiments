import GuardedWire
import ContextWidthRepair
import RawTwoRoundReport

set_option autoImplicit false
set_option maxRecDepth 8192
set_option exponentiation.threshold 4096

namespace Roadmap45.GuardBounds

open Nat.Partrec (Code)
open D5.S0.Rewriting
open P4PreparedEliminationRoot (A Γ rows raw root)
open TypedSKCodec (encodeInput encodeResult)
open TypedSKValueCodec (bitCode)
open private Scalar.code Scalar.value Scalar.correct comp pair fst snd lit guarded
  from D5.S0.Rewriting.TypedSKRunCode
open private guarded_value from FastGoalHalving
open private equalFlag_value from PairBoundaryCode
open private frame results check inputKey testNormal from Wire
open private expected testClaimFast from ClaimRepair
open private prepared compact inflate inflate_compact replayNormalizer from GuardedWire

def cap : Nat := 2 ^ 4096

def subject : Nat := bitCode (encodeInput Γ root)

def checkReceipt : Nat := Nat.pair 133425 (Nat.pair 5 (bitCode (encodeResult (.accepted A))))

def normReceipt : Nat := Nat.pair 103493 (Nat.pair 5 subject)

def replayReceipt : Nat := Nat.pair checkReceipt normReceipt

def physical : Nat := P4PositiveEndpoint.packet raw 38 subject replayReceipt

theorem physical_is_retained : physical = 1082057728877752575241190499459535209367969790595974434418455873153330340548795628348730896095094795438888522519285570369304805980068786228716118506025995152743042824649839684558963278719575309300842532708265043520972968848014390016216118643285350990803004119536428577763253181026059182046637875819537486609888062776446269418907524860537387995084733452124848272254725836014348716019722893111023872263034377151934789262927731717636391452352127886974503878733395780784742845623189971649884018910559030281731047600854331672412378858161504957126274956083703536973993460742911272517697968004358044472372339765098721403492613443137159939105339874142012408139532561952088022169561988004241298920236357738500721340366166560129944463856959982984809957636536360093979359120967877437048277658667881637089119204159067578878505010132826340559598242448402293067065469622811587890021145593121659413669774175695799976031671459746660204839617717969559074656952321291170 := by decide +kernel

private def resident : Nat :=
  Nat.pair (Nat.pair raw 38) (Nat.pair (Nat.pair subject subject)
    (Nat.pair checkReceipt (Nat.pair 103493 5)))

private theorem resident_eq : Scalar.value compact physical = resident := by
  simp only [physical, P4PositiveEndpoint.packet, compact, resident, frame, results, check,
    replayNormalizer, replayReceipt, normReceipt, comp, pair, fst, snd, Nat.unpair_pair]

private theorem check_one : Scalar.value testClaimFast physical = 1 := by
  have wanted : Scalar.value expected raw = 966 :=
    Part.some_inj.mp ((Scalar.correct expected _).symm.trans ClaimRepair.fixed_claim)
  have status : Nat.pair 5 (bitCode (encodeResult (.accepted A))) = 966 := by decide +kernel
  simp only [physical, P4PositiveEndpoint.packet, testClaimFast, comp, pair, guarded_value,
    fst, snd, inputKey, check, results, Nat.unpair_pair, replayReceipt, checkReceipt,
    wanted, status, equalFlag_value]
  rfl

private theorem prepared_eq : Scalar.value prepared physical = Nat.pair 1 resident := by
  simp only [prepared, pair, check_one, resident_eq]

private theorem normal_one : Scalar.value testNormal physical = 1 := by decide +kernel

/-- Arguments to the exact two conditional primitive recursions. The smaller
bound also covers the recursive base case, which uses one unit less fuel. -/
theorem fixed_guard_inputs :
    let checkCarry := Scalar.value prepared physical
    let normCarry := Scalar.value compact physical
    Scalar.value testClaimFast physical = 1 ∧
    Scalar.value testNormal (Scalar.value inflate normCarry) = 1 ∧
    (Nat.pair checkCarry 1).size = 3160 ∧ (Nat.pair normCarry 1).size = 1580 ∧
    Nat.pair checkCarry 1 < cap ∧ Nat.pair checkCarry 0 < cap - 1 ∧
    Nat.pair normCarry 1 < cap ∧ Nat.pair normCarry 0 < cap - 1 := by
  dsimp only
  rw [inflate_compact, normal_one, check_one, prepared_eq, resident_eq]
  decide +kernel

private theorem cap_pos : 0 < cap := Nat.two_pow_pos _
private theorem cap_split : (cap - 1) + 1 = cap := by
  have positive := cap_pos
  omega

/-- The actual positive branch of `guarded` applies its body to the original
resident argument. Only the wrapping constructor guards are discharged here. -/
theorem guarded_prec_one (carry : Nat) (body : Code)
    (entry : Nat.pair carry 1 < cap) (base : Nat.pair carry 0 < cap - 1) :
    (Code.prec .zero (.comp body .left)).evaln cap (Nat.pair carry 1) =
      body.evaln cap carry := by
  obtain ⟨k, hk⟩ : ∃ k, cap = k + 1 := ⟨cap - 1, cap_split.symm⟩
  rw [hk] at entry base ⊢
  cases k with
  | zero => omega
  | succ k =>
    have baseOk : Nat.pair carry 0 ≤ k := by omega
    have allowed : carry ≤ k := (Nat.left_le_pair _ _).trans baseOk
    have entryOk : Nat.pair carry 1 ≤ k + 1 := by omega
    have stepOk : Nat.pair carry (Nat.pair 0 0) ≤ k + 1 := by
      change Nat.pair carry 0 ≤ k + 1
      omega
    simp [Code.evaln, Nat.unpaired, Nat.unpair_pair, baseOk, allowed, entryOk, stepOk]

private theorem evaln_pair_at (x y : Code) (n a b : Nat)
    (hx : x.evaln cap n = some a) (hy : y.evaln cap n = some b) :
    (Code.pair x y).evaln cap n = some (Nat.pair a b) := by
  have fits : n < cap := Code.evaln_bound (show a ∈ x.evaln cap n from hx)
  have allowed : n ≤ cap - 1 := by omega
  rw [← cap_split, Code.evaln.eq_6]
  simp [allowed, cap_split, hx, hy]

private theorem evaln_comp_at (x y : Code) (n a b : Nat)
    (hy : y.evaln cap n = some a) (hx : x.evaln cap a = some b) :
    (Code.comp x y).evaln cap n = some b := by
  have fits : n < cap := Code.evaln_bound (show a ∈ y.evaln cap n from hy)
  have allowed : n ≤ cap - 1 := by omega
  rw [← cap_split, Code.evaln.eq_7]
  simp [allowed, cap_split, hx, hy]

private theorem raw_id : Code.id.evaln cap raw = some raw := by
  have fits : raw < cap := by decide +kernel
  have allowed : raw ≤ cap - 1 := by omega
  conv_lhs => rw [← cap_split]
  simp [Code.id, Code.evaln, allowed, Nat.pair_unpair]

def reportArg : Nat := PreparedPositiveHandoff.packet

/-- The report producer returns the original ordered table, ordered context,
and report as the right coordinate, leaving the original raw untouched. -/
def fromRawFrame (reportRest : Code) : Code :=
  .comp FastFromReport.fromReport (.pair Code.id reportRest)

/-- The replay producer consumes the recovered annotated subject and returns
the original two packed stop receipts in checker/normalizer order. -/
def prepare (reportRest replay : Code) : Code :=
  .pair (.pair Code.id ContextWidthRepair.widthCode)
    (.comp (.pair Code.id replay) (fromRawFrame reportRest))

def full (reportRest replay : Code) : Code :=
  .comp (GuardedWire.run 6) (prepare reportRest replay)

private theorem frame_id : Code.id.evaln cap subject = some subject := by
  have fits : subject < cap := by decide +kernel
  have allowed : subject ≤ cap - 1 := by omega
  conv_lhs => rw [← cap_split]
  simp [Code.id, Code.evaln, allowed, Nat.pair_unpair]

theorem prepare_exact (reportRest replay : Code)
    (report : reportRest.evaln cap raw = some reportArg.unpair.2)
    (frameResult : FastFromReport.fromReport.evaln cap reportArg = some subject)
    (widthResult : ContextWidthRepair.widthCode.evaln cap raw = some 38)
    (replayResult : replay.evaln cap subject = some replayReceipt) :
    (prepare reportRest replay).evaln cap raw = some physical := by
  have retain : (Code.pair Code.id reportRest).evaln cap raw = some reportArg := by
    have exactArg : Nat.pair raw reportArg.unpair.2 = reportArg := by decide +kernel
    rw [← exactArg]
    exact evaln_pair_at _ _ _ _ _ raw_id report
  have term := evaln_comp_at _ _ _ _ _ retain frameResult
  exact evaln_pair_at _ _ _ _ _
    (evaln_pair_at _ _ _ _ _ raw_id widthResult)
    (evaln_comp_at _ _ _ _ _ term (evaln_pair_at _ _ _ _ _ frame_id replayResult))

theorem full_exact (reportRest replay : Code) (wire : Nat)
    (report : reportRest.evaln cap raw = some reportArg.unpair.2)
    (frameResult : FastFromReport.fromReport.evaln cap reportArg = some subject)
    (widthResult : ContextWidthRepair.widthCode.evaln cap raw = some 38)
    (replayResult : replay.evaln cap subject = some replayReceipt)
    (guardResult : (GuardedWire.run 6).evaln cap physical = some wire) :
    (full reportRest replay).evaln cap raw = some wire :=
  evaln_comp_at _ _ _ _ _ (prepare_exact reportRest replay report frameResult widthResult replayResult)
    guardResult

/-- Reuse the original raw→table input and the exact two-round report
producer, retaining the table and context coordinates needed by fromReport. -/
def originalReportRest : Code :=
  .comp (.pair .left (.pair (.comp .left .right) P4TwoRoundReport.produce))
    P4RawTwoRoundReport.prepare

private theorem left_at (a b : Nat) (fits : Nat.pair a b < cap) :
    Code.left.evaln cap (Nat.pair a b) = some a := by
  have allowed : Nat.pair a b ≤ cap - 1 := by omega
  rw [← cap_split, Code.evaln.eq_4]
  simp [allowed, Nat.unpair_pair]

private theorem right_at (a b : Nat) (fits : Nat.pair a b < cap) :
    Code.right.evaln cap (Nat.pair a b) = some b := by
  have allowed : Nat.pair a b ≤ cap - 1 := by omega
  rw [← cap_split, Code.evaln.eq_5]
  simp [allowed, Nat.unpair_pair]

theorem original_report_rest_exact
    (table : P4RawTwoRoundReport.prepare.evaln cap raw =
      some (P4TwoRoundReport.input rows Γ raw))
    (rule : P4TwoRoundReport.produce.evaln cap (P4TwoRoundReport.input rows Γ raw) =
      some 59798117134137131615447479306) :
    originalReportRest.evaln cap raw = some reportArg.unpair.2 := by
  let f := TypeFieldSequence.pack rows
  let c := TypeFieldSequence.pack Γ
  have fit : Nat.pair f (Nat.pair c raw) < cap := by decide +kernel
  have tailFit : Nat.pair c raw < cap := (Nat.right_le_pair _ _).trans_lt fit
  have right := right_at f (Nat.pair c raw) fit
  have left := left_at f (Nat.pair c raw) fit
  have ctx := evaln_comp_at _ _ _ _ _ right (left_at c raw tailFit)
  have rest := evaln_pair_at _ _ _ _ _ left (evaln_pair_at _ _ _ _ _ ctx rule)
  have result := evaln_comp_at _ _ _ _ _ table rest
  have same : Nat.pair f (Nat.pair c 59798117134137131615447479306) =
      reportArg.unpair.2 := by decide +kernel
  rw [same] at result
  exact result

theorem original_full_exact (replay : Code) (wire : Nat)
    (table : P4RawTwoRoundReport.prepare.evaln cap raw =
      some (P4TwoRoundReport.input rows Γ raw))
    (rule : P4TwoRoundReport.produce.evaln cap (P4TwoRoundReport.input rows Γ raw) =
      some 59798117134137131615447479306)
    (frameResult : FastFromReport.fromReport.evaln cap reportArg = some subject)
    (widthResult : ContextWidthRepair.widthCode.evaln cap raw = some 38)
    (replayResult : replay.evaln cap subject = some replayReceipt)
    (guardResult : (GuardedWire.run 6).evaln cap physical = some wire) :
    (full originalReportRest replay).evaln cap raw = some wire :=
  full_exact _ _ _ (original_report_rest_exact table rule) frameResult widthResult
    replayResult guardResult

/-- Both actual guard wrappers resume at the same cap after the selected
positive branch, with no assumption about the body evaluator's result. -/
theorem fixed_guard_resumes (checkerBody normalBody : Code) :
    let checkCarry := Scalar.value prepared physical
    let normCarry := Scalar.value compact physical
    (Code.prec .zero (.comp checkerBody .left)).evaln cap (Nat.pair checkCarry 1) =
      checkerBody.evaln cap checkCarry ∧
    (Code.prec .zero (.comp normalBody .left)).evaln cap (Nat.pair normCarry 1) =
      normalBody.evaln cap normCarry := by
  obtain ⟨_, _, _, _, checkEntry, checkBase, normEntry, normBase⟩ := fixed_guard_inputs
  exact ⟨guarded_prec_one _ _ checkEntry checkBase, guarded_prec_one _ _ normEntry normBase⟩

#print axioms physical_is_retained
#print axioms fixed_guard_inputs
#print axioms guarded_prec_one
#print axioms fixed_guard_resumes
#print axioms prepare_exact
#print axioms original_full_exact

end Roadmap45.GuardBounds
