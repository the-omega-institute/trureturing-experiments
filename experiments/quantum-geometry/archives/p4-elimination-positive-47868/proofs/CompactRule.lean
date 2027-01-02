import CompactPriority
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4CompactRule

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKProofSearch (Rule)
open P4WorldIndices (world numberedRule)
open P4CompactRowRead (wire)
open P4CompactIntro (readThenIntro joined)
open P4CompactPriority (selectElim elimination)
open private parameters result from CompactPriority
open private Scalar Scalar.mk Scalar.code Scalar.value Scalar.correct
  fst snd comp pair lit sub dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private member_bit getBit bit_value introRead introRead_exact
  ruleNumber choiceRow Choice Choice.article enable row_find multiply
  from BitmapRoundCode
open private D5.S0.Rewriting.P4AddressCode.introAddress from BitmapRoundCode
open private introFlag elimFlag from WorldIndices

/-- A compact rule request contains world, goal bit, old marks and one row. -/
private def request (w bit old row : Nat) : Nat :=
  Nat.pair (Nat.pair w bit) (Nat.pair old row)

private def oldMarks : Scalar := comp fst snd
private def rowWire : Scalar := comp snd snd
private def worldIndex : Scalar := comp fst fst
private def width : Scalar := comp fst (comp fst rowWire)
private def calcBase : Scalar := comp multiply (pair worldIndex width)

open private actualIntro from FactoredRules
open private select from CompactRowRead
open P4PairPredecessor (fast)
open private scan from CompactPriority
open private inc arg choose from D5.S0.Rewriting.TypedSKRunCode

private def col (i : Nat) : Scalar := comp fast (comp select (pair snd (lit i)))
private def introCore : Scalar := comp actualIntro
  (pair (pair (comp fst (comp fst snd)) fst) (pair (col 0) (col 1)))
private def introAt : Scalar := comp introCore (pair worldIndex rowWire)

private theorem introCore_code : Scalar.code introCore = readThenIntro := rfl

private theorem intro_at (w bit old row : Nat) :
    Scalar.value introAt (request w bit old row) =
      Scalar.value introCore (Nat.pair w row) := by
  simp only [introAt, request, comp, pair, fst, snd, Nat.unpair_pair, worldIndex, rowWire]

private def introBit : Scalar :=
  comp (dispatch snd (lit 0) (comp getBit (pair fst (comp fast snd))))
    (pair oldMarks introAt)

private def hypBit : Scalar := comp getBit fst
private def elimCore : Scalar := comp scan
  (pair (pair (pair oldMarks calcBase) rowWire) width)
private def ordered : Scalar :=
  dispatch hypBit (dispatch introBit elimCore (lit 2)) (lit 1)

def nextRule : Code := Scalar.code ordered

private theorem elim_matches (u : List Ty) (w bit old : Nat) (goal : Ty) (distinct : u.Nodup) :
    Scalar.value elimCore (request w bit old (wire u goal)) =
      (((u.map (fun domain => result old (choiceRow u w goal domain))).find? (· != 0))).getD 0 := by
  have ev := elimination u w goal old distinct
  rw [selectElim, Scalar.correct, Part.some_inj] at ev
  simpa only [elimCore, comp, pair, oldMarks, calcBase, worldIndex, width, rowWire, fst, snd,
    Nat.unpair_pair, request, wire, multiply, parameters] using ev

private theorem intro_matches (u : List Ty) (w bit old : Nat) (goal : Ty)
    (distinct : u.Nodup) (bound : w < 2 ^ u.length)
    (domains : ∀ l r, goal = .arr l r → l ∈ u) :
    Scalar.value introBit (request w bit old (wire u goal)) =
      if introFlag u old w goal then 1 else 0 := by
  have observation := (Scalar.correct introCore (Nat.pair w (wire u goal))).symm.trans
    (introCore_code ▸ joined u goal w distinct bound domains)
  have addressExact := Part.some_inj.mp observation
  have key : Scalar.value introAt (request w bit old (wire u goal)) =
      D5.S0.Rewriting.P4AddressCode.introAddress u w goal :=
    (intro_at w bit old _).trans addressExact
  simp only [introBit, comp, pair, dispatch_value, oldMarks, fst, snd, Nat.unpair_pair, request, lit]
  rw [show Scalar.value introAt (Nat.pair (Nat.pair w bit) (Nat.pair old (wire u goal))) =
    D5.S0.Rewriting.P4AddressCode.introAddress u w goal from key, ← introRead_exact]
  cases last : D5.S0.Rewriting.P4AddressCode.introAddress u w goal with
  | zero => simp [introRead]
  | succ n =>
    have pred : Scalar.value fast (n+1) = n := by
      have exact := (Scalar.correct fast (n+1)).symm.trans (P4PairPredecessor.code_eval (n+1))
      exact Part.some_inj.mp exact
    simp only [Nat.succ_ne_zero, ite_false, bit_value, pred]
    change (if old.testBit n then (1 : Nat) else 0) =
      (if introRead old (n+1) then (1 : Nat) else 0)
    rfl

private theorem first_result (cs : List Choice) (old : Nat) :
    (((cs.map (result old)).find? (· != 0)).getD 0) =
      ((cs.find? (enable old)).map Choice.article).getD 0 := by
  induction cs with
  | nil => rfl
  | cons c rest ih =>
    have nonzero : enable old c = true → Choice.article c ≠ 0 := by
      intro found
      simp [enable] at found
      exact found.2
    simp only [List.map_cons, List.find?_cons]
    cases ready : enable old c with
    | false => simpa [result, ready] using ih
    | true =>
      have selected : (Choice.article c != 0) = true := by simpa using nonzero ready
      simp [result, ready, selected]

/-- Consumes the actual factored row. The checker reads older marks only and
respects the original hyp, intro and first enabled elimination order. -/
theorem source_rule (u : List Ty) (w old : Nat) (goal : Ty)
    (distinct : u.Nodup) (bound : w < 2 ^ u.length) (found : goal ∈ u)
    (domains : ∀ l r, goal = .arr l r → l ∈ u) :
    nextRule.eval (request w (u.length-1-u.idxOf goal) old (wire u goal)) =
      Part.some (ruleNumber u (numberedRule u old w goal)) := by
  let index := u.length-1-u.idxOf goal
  let x := request w index old (wire u goal)
  have hypExact : Scalar.value hypBit x = if goal ∈ world u w then 1 else 0 := by
    simp only [x, hypBit, comp, fst, request, Nat.unpair_pair, bit_value, index,
      ← member_bit u w goal distinct bound found]
    split <;> simp_all
  have introExact : Scalar.value introBit x = if introFlag u old w goal then 1 else 0 :=
    intro_matches u w index old goal distinct bound domains
  have elims := elim_matches u w index old goal distinct
  have elimExact : Scalar.value elimCore x =
      ((u.find? (elimFlag u old w goal)).map (fun domain => u.idxOf domain+3)).getD 0 := by
    change Scalar.value elimCore (request w index old (wire u goal)) = _
    rw [elims]
    change (((u.map ((result old) ∘ (choiceRow u w goal))).find? (· != 0))).getD 0 = _
    rw [← List.map_map, first_result, row_find]
  change (Scalar.code ordered).eval x = _
  rw [Scalar.correct]
  simp only [ordered, dispatch_value, hypExact, lit, introExact, elimExact]
  unfold numberedRule
  by_cases hyp : goal ∈ world u w
  · simp [hyp, ruleNumber]
  · cases h : introFlag u old w goal
    · simp only [hyp, Bool.false_eq_true, ite_false, ite_true]
      cases picked : u.find? (elimFlag u old w goal) <;> simp [ruleNumber]
    · simp [hyp, ruleNumber]

#print axioms source_rule
end D5.S0.Rewriting.P4CompactRule
