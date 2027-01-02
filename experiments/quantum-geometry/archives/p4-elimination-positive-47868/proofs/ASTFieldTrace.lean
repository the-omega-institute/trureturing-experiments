import ASTBitActions

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ASTTableCapacity

open Nat.Partrec (Code)
open D5.S0.Rewriting D5.S0.Rewriting.P4Radix P4Radix.LoadCheck
open Roadmap45.IndexedWindow.Bounded (big)
open P4Radix.Checker.Wide (evaln_comp_frame)
open P4Radix.ImportWord (word bit)
open P4WideDigits (readAt read_at)
open TypedSKCodec (Bits)
open TypeFieldAST (ast)
open TypedSK (Ty)
open P4PreparedEliminationRoot (A C)
open Lax51Proofs.RamToTM (bitsValue)
local notation "rootB" => P4PreparedEliminationRoot.B
local notation "ceiling" => GuardBounds.cap
open private Scalar Scalar.code Scalar.value fst snd lit comp pair arg
  from D5.S0.Rewriting.TypedSKRunCode
open private D5.S0.Rewriting.P4OrderedASTTable.env D5.S0.Rewriting.P4OrderedASTTable.tick
  D5.S0.Rewriting.P4OrderedASTTable.scan from OrderedASTTable
open private branch_value bitsOf from OrderedASTTable
open private bitStep from TypeFieldAST
open private branch from AtomSingleTest
open private lessFlag lessFlag_value from PairBoundaryCode
open private bit_eq from WideDigits
open private bitsAt from RawFrameExact
open private flagGate projectionHit from ScanIngressCapacity
open private compareAdmissible wideBits from PositiveFrontCapacity
open private bitOperand from ASTBitCapacity
open private fieldStart from ASTFieldCapacity

private def tagAt (bytes : Bits) : Nat → Nat
  | 0 => 2
  | i+1 =>
    let tag := tagAt bytes i
    if i < bytes.length then Scalar.value bitStep (Nat.pair (bytes.getD i false).toNat tag.unpair.2)
    else tag

def fieldFrame (bytes : Bits) (i : Nat) : Nat := Nat.pair (D5.S0.Rewriting.P4OrderedASTTable.env bytes) (tagAt bytes i)

private def sane (bytes : Bits) (i : Nat) : Bool :=
  let n := tagAt bytes i
  let c := n.unpair.2
  decide (n.unpair.1 = 1 ∧ n < 2^384 ∧
    c.unpair.1.unpair.1 ≤ 4 ∧ c.unpair.1.unpair.2 ≤ 20 ∧
    Scalar.value bitStep (Nat.pair (bytes.getD i false).toNat c) < 2^512)

private def checked (bytes : Bits) : Nat → Bool
  | 0 => sane bytes 0
  | i+1 => checked bytes i && sane bytes (i+1)

private theorem admissibleAt {bytes : Bits} {n : Nat} (ok : checked bytes n = true) :
    ∀ j ≤ n, sane bytes j = true := by
  induction n with
  | zero =>
    intro j hj
    have eq : j = 0 := by omega
    simpa only [eq, checked] using ok
  | succ n ih =>
    have both : checked bytes n = true ∧ sane bytes (n+1) = true := by
      simpa only [checked, Bool.and_eq_true_iff] using ok
    intro j hj
    by_cases last : j = n+1
    · simpa only [last] using both.2
    · exact ih both.1 j (by omega)

private theorem positiveValue {x y : Nat} {p act ingress : Scalar}
    (yes : Scalar.value p x = 1) (args : Scalar.value ingress x = y) :
    Scalar.value (branch p (lit 0) (comp act ingress)) x = Scalar.value act y := by
  simp only [branch_value, yes, one_ne_zero, ite_false, comp, args]

private theorem gateValue {x n d : Nat} {p u v : Scalar} {taken : Prop} [Decidable taken]
    (test : Scalar.value p x = if taken then 1 else 0)
    (yes : taken → Scalar.value v x = n) (no : ¬ taken → Scalar.value u x = d) :
    Scalar.value (branch p u v) x = if taken then n else d := by
  rw [branch_value, test]
  by_cases h : taken
  · simp only [h, ite_true, one_ne_zero, ite_false, yes h]
  · simp only [h, ite_false, ite_true, no h]

private theorem pairedValue {x e s : Nat} {p : Scalar} (left : Scalar.value fst x = e)
    (body : Scalar.value p x = s) : Scalar.value (pair fst p) x = Nat.pair e s :=
  congrArg₂ Nat.pair left body

private theorem boundedFieldTick (bytes : Bits) (width : bytes.length ≤ 20)
    (j : Nat) (hj : j < 20) (good : sane bytes j = true) :
    (Scalar.code (D5.S0.Rewriting.P4OrderedASTTable.tick j)).evaln ceiling (fieldFrame bytes j) =
      some (fieldFrame bytes (j+1)) := by
  let tag := tagAt bytes j
  let c := tag.unpair.2
  let digit := comp (readAt 5 j) (comp snd fst)
  let x := fieldFrame bytes j
  let number := (bytes.getD j false).toNat
  let test := comp lessFlag (pair (lit j) (comp fst fst))
  let live := branch (comp fst snd) (lit 0) (comp bitStep (pair digit (comp snd snd)))
  have ok : tag.unpair.1 = 1 ∧  tag < 2^384 ∧ c.unpair.1.unpair.1 ≤ 4 ∧
    c.unpair.1.unpair.2 ≤ 20 ∧ Scalar.value bitStep (Nat.pair number c) < 2^512 := of_decide_eq_true good
  have envWidth : B 384 (D5.S0.Rewriting.P4OrderedASTTable.env bytes) :=
    grow (bound (p:=128) (width.trans_lt (by decide)) (wideBits 5 (by decide) _)) (by decide)
  have fullB : B 768 x := bound envWidth ok.2.1
  have full := big enoughCap (grow fullB (by decide))
  have widthPath : Hit ceiling (comp fst fst) x := left (f full) (subL full)
  have inside : Hit ceiling test x := by
    have n : j < ceiling := hj.trans (by decide +kernel)
    apply chain (both (constHit full n) widthPath)
    simp only [pair, lit, comp, fst, x, fieldFrame, D5.S0.Rewriting.P4OrderedASTTable.env, Nat.unpair_pair]
    exact compareAdmissible enoughCap (hj.trans (by decide)) (width.trans_lt (by decide))
  have insideVal : Scalar.value test x = if j < bytes.length then 1 else 0 := by
    simp only [test, comp, pair, lit, fst, x, fieldFrame, D5.S0.Rewriting.P4OrderedASTTable.env,
      Nat.unpair_pair, lessFlag_value]
  have read : Hit ceiling digit x :=
    chain (right (f full) (subL full)) (projectionHit (subR (subL full)) 5 j)
  have digitVal : Scalar.value digit x = number := by
    have cell := read_at 5 j (bit (bitsValue bytes)) (hj.trans (by decide))
    simp only [digit, comp, fst, snd, x, fieldFrame, D5.S0.Rewriting.P4OrderedASTTable.env,
      Nat.unpair_pair, word, cell, bit_eq, bitsAt, number]
  have bval : number ≤ 1 := by dsimp [number]; cases bytes.getD j false <;> decide
  have rightC : Hit ceiling (comp snd snd) x := right (s full) (subR full)
  have cval : Scalar.value (comp snd snd) x = c := by
    simp only [comp, snd, x, fieldFrame, Nat.unpair_pair, c, tag]
  have stepRoom : B 1024 (Nat.pair number c) :=
    grow (bound (small (p:=384) (by decide) bval) (rightB (show B 384 tag from ok.2.1))) (by decide)
  have shape : Nat.pair number c = bitOperand number c.unpair.1.unpair.1 c.unpair.1.unpair.2 c.unpair.2 := by
    rw [bitOperand, Nat.pair_unpair, Nat.pair_unpair]
  have step : Hit ceiling bitStep (Nat.pair number c) := by
    rw [shape] at stepRoom ⊢
    have out := ok.2.2.2.2
    rw [shape] at out
    exact bitStepHit bval ok.2.2.1 ok.2.2.2.1 (grow (rightB (rightB (show B 384 tag from ok.2.1))) (by decide)) stepRoom out
  have inputValue : Scalar.value (pair digit (comp snd snd)) x = Nat.pair number c := by
    simp only [pair, digitVal, cval]
  have stepBody : Hit ceiling (comp bitStep (pair digit (comp snd snd))) x :=
    chain (both read rightC) (inputValue.symm ▸ step)
  have active : Hit ceiling (comp fst snd) x := left (s full) (subR full)
  have activeVal : Scalar.value (comp fst snd) x = 1 := by
    simp only [x, fieldFrame, comp, fst, snd, Nat.unpair_pair]
    exact ok.1
  have liveHit : Hit ceiling live x :=
    flagGate fullB le_rfl active activeVal (by simpa only [one_ne_zero, ite_false] using stepBody)
  have picked : Hit ceiling (branch test snd live) x := by
    by_cases isIn : j < bytes.length
    · refine flagGate fullB (b:=1) le_rfl inside (insideVal.trans (ite_eq_left isIn)) ?_
      simpa only [one_ne_zero, ite_false] using liveHit
    · refine flagGate fullB (b:=0) (by decide) inside (insideVal.trans (ite_eq_right isIn)) ?_
      simpa using (s full)
  have run : Hit ceiling (D5.S0.Rewriting.P4OrderedASTTable.tick j) x := both (f full) picked
  have liveVal : Scalar.value live x = Scalar.value bitStep (Nat.pair number c) :=
    positiveValue (act:=bitStep) activeVal inputValue
  have pickVal : Scalar.value (branch test snd live) x = tagAt bytes (j+1) :=
    gateValue insideVal (fun _ => liveVal) (fun _ => by simp only [snd, x, fieldFrame, Nat.unpair_pair])
  have leftEq : Scalar.value fst x = D5.S0.Rewriting.P4OrderedASTTable.env bytes := by
    simp only [fst, x, fieldFrame, Nat.unpair_pair]
  have value : Scalar.value (D5.S0.Rewriting.P4OrderedASTTable.tick j) x = fieldFrame bytes (j+1) :=
    pairedValue leftEq pickVal
  exact run.trans (congrArg some value)

private theorem fieldChunk (bytes : Bits) (width : bytes.length ≤ 20) (start len : Nat)
    (within : start+len ≤ 20) (good : ∀ i, start ≤ i → i ≤ start+len → sane bytes i = true) :
    (Scalar.code (D5.S0.Rewriting.P4OrderedASTTable.scan start len)).evaln ceiling (fieldFrame bytes start) =
      some (fieldFrame bytes (start+len)) := by
  induction len generalizing start with
  | zero =>
    have checked := good start le_rfl (by omega)
    have admissible : (tagAt bytes start).unpair.1 = 1 ∧ (tagAt bytes start) < 2^384 ∧ _ :=
      of_decide_eq_true checked
    have envWidth : B 384 (D5.S0.Rewriting.P4OrderedASTTable.env bytes) :=
      grow (bound (p:=128) (width.trans_lt (by decide)) (wideBits 5 (by decide) _)) (by decide)
    have fit : B 768 (fieldFrame bytes start) := bound envWidth admissible.2.1
    rw [Nat.add_zero]
    exact idHit (big enoughCap (grow fit (by decide)))
  | succ len ih =>
    have step := boundedFieldTick bytes width start (by omega) (good _ le_rfl (by omega))
    have more := ih (start+1) (by omega) (fun i lo hi => good i (by omega) (by omega))
    change (Code.comp (Scalar.code (D5.S0.Rewriting.P4OrderedASTTable.scan (start+1) len))
      (Scalar.code (D5.S0.Rewriting.P4OrderedASTTable.tick start))).evaln ceiling (fieldFrame bytes start) = _
    rw [evaln_comp_frame, step, Option.bind_some, show start+(len+1) = start+1+len by omega]
    exact more

def finalTag (t : Ty) : Nat :=
  Nat.pair 1 (Nat.pair (Nat.pair 1 0) (Nat.pair 1 (Nat.pair (ast t) 0)))

theorem fieldChecks :
    checked (bitsOf A) 20 = true ∧ checked (bitsOf rootB) 20 = true ∧ checked (bitsOf C) 20 = true ∧
    tagAt (bitsOf A) 20 = finalTag A ∧ tagAt (bitsOf rootB) 20 = finalTag rootB ∧
    tagAt (bitsOf C) 20 = finalTag C := by
  decide +kernel

theorem fieldScan (t : Ty) (fixture : t = A ∨ t = rootB ∨ t = C) :
    (Scalar.code (D5.S0.Rewriting.P4OrderedASTTable.scan 0 20)).evaln ceiling (fieldStart (bitsOf t)) =
      some (Nat.pair (D5.S0.Rewriting.P4OrderedASTTable.env (bitsOf t)) (finalTag t)) := by
  have width : (bitsOf t).length ≤ 20 := by rcases fixture with rfl|rfl|rfl <;> decide +kernel
  have ready : checked (bitsOf t) 20 = true := by
    rcases fixture with rfl|rfl|rfl
    · exact fieldChecks.1
    · exact fieldChecks.2.1
    · exact fieldChecks.2.2.1
  have endTag : tagAt (bitsOf t) 20 = finalTag t := by
    rcases fixture with rfl|rfl|rfl
    · exact fieldChecks.2.2.2.1
    · exact fieldChecks.2.2.2.2.1
    · exact fieldChecks.2.2.2.2.2
  have ran := fieldChunk (bitsOf t) width 0 20 (by decide) (fun j _ jFit => admissibleAt ready j jFit)
  change (Scalar.code (D5.S0.Rewriting.P4OrderedASTTable.scan 0 20)).evaln ceiling (fieldFrame (bitsOf t) 0) = _
  rw [ran]
  simp only [fieldFrame, Nat.zero_add, endTag]

#print axioms fieldChecks
#print axioms fieldScan
end Roadmap45.ASTTableCapacity
