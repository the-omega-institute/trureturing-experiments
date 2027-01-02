import Batteries.Tactic.OpenPrivate
import D5.S0.Rewriting.TypedSKRunCode
import WorldIndices

set_option autoImplicit false
namespace D5.S0.Rewriting.P4AddressCode
open Nat.Partrec (Code)
open private Scalar Scalar.mk Scalar.code Scalar.value Scalar.correct arg lit inc fst snd comp pair repeatStep pred sub add divide positive
  choose below sub_value add_value below_value divide_value
  from D5.S0.Rewriting.TypedSKRunCode

private def twice : Scalar := add arg arg
private theorem twice_value (n : Nat) : Scalar.value twice n = 2 * n := by
  simp [twice, add_value, arg, Nat.two_mul]

private def powerOfTwo : Scalar := comp (repeatStep twice) (pair (lit 1) arg)

private theorem power_value (n : Nat) : Scalar.value powerOfTwo n = 2 ^ n := by
  simp only [powerOfTwo, comp, pair, lit, arg, repeatStep, Nat.unpair_pair, id_eq]
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [Function.iterate_succ_apply', twice_value, ih, Nat.pow_succ, Nat.mul_comm]

private def multiplyStep : Scalar := add fst (comp snd snd)
-- primitive recursion receives (a,(i,previous))
private def multiply : Scalar := Scalar.mk (.prec .zero (Scalar.code multiplyStep))
  (fun n => n.unpair.1 * n.unpair.2) (fun n => by
    obtain ⟨x,k,rfl⟩ : ∃ x k, Nat.pair x k = n :=
      ⟨n.unpair.1,n.unpair.2,Nat.pair_unpair n⟩
    simp only [Nat.unpair_pair]
    induction k with
    | zero => rw [Code.eval_prec_zero, Nat.mul_zero]; rfl
    | succ k ih =>
      rw [Code.eval_prec_succ, ih]
      simp only [Part.bind_eq_bind, Part.bind_some]
      rw [Scalar.correct]
      simp [multiplyStep, add_value, fst, snd, comp, Nat.mul_succ, Nat.add_comm]

  )

private def address : Scalar :=
  add (comp multiply (pair (comp fst fst) (comp snd fst))) snd

private theorem address_value (world width goal : Nat) :
    Scalar.value address (Nat.pair (Nat.pair world width) goal) = world * width + goal := by
  simp [address, add_value, comp, pair, fst, snd, multiply]

private def half : Scalar := comp fst (divide 2)
private def parity : Scalar := comp snd (divide 2)

private theorem half_value (n : Nat) : Scalar.value half n = n / 2 := by
  simp only [half, comp, fst, divide_value 2 rfl, Nat.unpair_pair]

private theorem parity_value (n : Nat) : Scalar.value parity n = n % 2 := by
  simp only [parity, comp, snd, divide_value 2 rfl, Nat.unpair_pair]

private def getBit : Scalar := comp parity (repeatStep half)

private theorem bit_value (bits position : Nat) :
    Scalar.value getBit (Nat.pair bits position) = if bits.testBit position then 1 else 0 := by
  simp only [getBit, comp, repeatStep, Nat.unpair_pair]
  have loop (k : Nat) : ((Scalar.value half)^[k]) bits = bits / 2 ^ k := by
    induction k with
    | zero => simp
    | succ k ih =>
      rw [Function.iterate_succ_apply', half_value, ih, Nat.div_div_eq_div_mul, Nat.pow_succ]
  rw [loop, parity_value, Nat.testBit_eq_decide_div_mod_eq]
  have remainder := Nat.mod_lt (bits / 2 ^ position) (by decide : 0 < 2)
  by_cases h : bits / 2 ^ position % 2 = 1
  · simp [h]
  · have zero : bits / 2 ^ position % 2 = 0 := by omega
    simp [zero]

/-- Object code computes the exact bitmap slot from world/formula indices. -/
theorem address_eval (world width goal : Nat) :
    Code.eval (Scalar.code address) (Nat.pair (Nat.pair world width) goal) =
      Part.some (world * width + goal) := (Scalar.correct address _).trans (congrArg _ (address_value _ _ _))

/-- Object code reads the original selected bit as 0 or 1. -/
theorem getBit_eval (bits position : Nat) :
    Code.eval (Scalar.code getBit) (Nat.pair bits position) = Part.some (if bits.testBit position then 1 else 0) :=
  (Scalar.correct getBit _).trans (congrArg _ (bit_value _ _))

private def selectedHead : Scalar := comp getBit (pair fst (comp fst snd))
private def selectedTail : Scalar := comp getBit (pair fst (comp snd snd))

private def premises : Scalar := choose selectedHead (lit 0) selectedTail

/-- Runtime input carries the old marks and the two addresses. Code succeeds
with one exactly when both older premises have been marked. -/
theorem premises_eval (bits first second : Nat) :
    Code.eval (Scalar.code premises) (Nat.pair bits (Nat.pair first second)) =
      Part.some (if bits.testBit first && bits.testBit second then 1 else 0) := by
  rw [Scalar.correct]
  have lhs : Scalar.value selectedHead (Nat.pair bits (Nat.pair first second)) =
      if bits.testBit first then 1 else 0 := by
    simp [selectedHead, comp, pair, fst, snd, bit_value]
  have rhs : Scalar.value selectedTail (Nat.pair bits (Nat.pair first second)) =
      if bits.testBit second then 1 else 0 := by
    simp [selectedTail, comp, pair, fst, snd, bit_value]
  simp only [premises, choose, lit] at ⊢
  rw [lhs, rhs]
  cases bits.testBit first <;> cases bits.testBit second <;> rfl

private def rulePriority : Scalar :=
  choose fst (choose (comp fst snd) (comp snd snd) (lit 2)) (lit 1)

/-- The numeric control emits hyp 1 before intro 2, otherwise it passes through
the preselected elimination code or zero. The flags belong to the prior round. -/
theorem rulePriority_eval (hyp intro : Bool) (elimination : Nat) :
    Code.eval (Scalar.code rulePriority)
      (Nat.pair (if hyp then 1 else 0) (Nat.pair (if intro then 1 else 0) elimination)) =
      Part.some (if hyp then 1 else if intro then 2 else elimination) := by
  rw [Scalar.correct]
  cases hyp <;> cases intro <;> simp [rulePriority, choose, fst, snd, lit, comp]

private structure Choice where
  article : Nat
  formula : Nat
  argument : Nat
  deriving DecidableEq, Repr

private def Choice.encode (c : Choice) : Nat :=
  Nat.pair c.article (Nat.pair c.formula c.argument)

private def headNum (n : Nat) : Nat := n.unpair.2.unpair.1
private def tailNum (n : Nat) : Nat := Nat.pair (n.unpair.1 - 1) n.unpair.2.unpair.2
private def consNum (a n : Nat) : Nat := Nat.pair (n.unpair.1 + 1) (Nat.pair a n.unpair.2)

private def head (s : Scalar) : Scalar := comp fst (comp snd s)
private def tail (s : Scalar) : Scalar :=
  pair (comp pred (comp fst s)) (comp snd (comp snd s))

private theorem head_value (s : Scalar) (x : Nat) :
    Scalar.value (head s) x = headNum (Scalar.value s x) := rfl
private theorem tail_value (s : Scalar) (x : Nat) :
    Scalar.value (tail s) x = tailNum (Scalar.value s x) := rfl

private def rows : List Choice → Nat
  | [] => 0
  | c :: rest => consNum c.encode (rows rest)

private theorem rows_count (cs : List Choice) : (rows cs).unpair.1 = cs.length := by
  induction cs with
  | nil => rfl
  | cons c cs ih => simp [rows, consNum, ih]

private theorem head_rows (c : Choice) (cs : List Choice) :
    headNum (rows (c :: cs)) = c.encode := by
  simp [rows, consNum, headNum]

private theorem tail_rows (c : Choice) (cs : List Choice) :
    tailNum (rows (c :: cs)) = rows cs := by
  simp [rows, consNum, tailNum, Nat.pair_unpair]

private def state (old queue found : Nat) : Nat := Nat.pair old (Nat.pair queue found)

private def pendingRows : Scalar := comp fst snd
private def foundRule : Scalar := comp snd snd
private def currentRow : Scalar := head pendingRows
private def currentPremises : Scalar := comp premises (pair fst (comp snd currentRow))
private def currentRule : Scalar := comp fst currentRow
private def keepOrPick : Scalar := choose currentPremises (lit 0) currentRule
private def stepElimination : Scalar :=
  choose foundRule (pair fst (pair (tail pendingRows) keepOrPick)) arg

private def enable (old : Nat) (c : Choice) : Bool :=
  (old.testBit c.formula && old.testBit c.argument) && decide (c.article ≠ 0)

private theorem step_picked (old queue found : Nat) (chosen : found ≠ 0) :
    Scalar.value stepElimination (state old queue found) = state old queue found := by
  simp [stepElimination, choose, state, foundRule, comp, arg, fst, snd, chosen]

private theorem step_unpicked (old : Nat) (c : Choice) (cs : List Choice) :
    Scalar.value stepElimination (state old (rows (c :: cs)) 0) =
      state old (rows cs) (if enable old c then c.article else 0) := by
  have b := Part.some_inj.mp ((Scalar.correct premises (Nat.pair old (Nat.pair c.formula c.argument))).symm.trans
    (premises_eval old c.formula c.argument))
  have ready : Scalar.value currentPremises (state old (rows (c :: cs)) 0) =
      (if old.testBit c.formula && old.testBit c.argument then 1 else 0) := by
    simpa [currentPremises, currentRow, state, comp, pair, fst, snd, head_value,
      pendingRows, head_rows, Choice.encode] using b
  have headRule : Scalar.value currentRule (state old (rows (c :: cs)) 0) = c.article := by
    simp [currentRule, currentRow, pendingRows, comp, fst, snd, head_value, state, head_rows, Choice.encode]
  have cut : Scalar.value (tail pendingRows) (state old (rows (c :: cs)) 0) = rows cs := by
    simp [tail_value, pendingRows, comp, fst, snd, state, tail_rows]
  have answer : Scalar.value keepOrPick (state old (rows (c :: cs)) 0) =
      (if enable old c then c.article else 0) := by
    simp only [keepOrPick, choose, ready, headRule, lit]
    cases x : old.testBit c.formula <;> cases y : old.testBit c.argument <;>
      simp [enable, x, y]
  have unpicked : Scalar.value foundRule (state old (rows (c :: cs)) 0) = 0 := by
    simp [foundRule, comp, snd, state]
  simp only [stepElimination, choose, unpicked, ite_true, pair, cut, answer]
  simp only [state, fst, Nat.unpair_pair]

private theorem stable_found (old queue picked count : Nat) (valid : picked ≠ 0) :
    ((Scalar.value stepElimination)^[count]) (state old queue picked) = state old queue picked := by
  induction count with
  | zero => rfl
  | succ count ih => rw [Function.iterate_succ_apply', ih, step_picked _ _ _ valid]

private theorem first_enabled (old : Nat) (cs : List Choice) :
    Scalar.value foundRule (((Scalar.value stepElimination)^[cs.length]) (state old (rows cs) 0)) =
      ((cs.find? (enable old)).map Choice.article).getD 0 := by
  induction cs with
  | nil => simp [foundRule, comp, snd, state]
  | cons c cs ih =>
    simp only [List.length_cons, Function.iterate_succ_apply, step_unpicked, List.find?_cons]
    cases enabled : enable old c with
    | false => simpa only [Bool.false_eq_true, ite_false] using ih
    | true =>
      have ne : c.article ≠ 0 := by
        simp only [enable, Bool.and_eq_true, decide_eq_true_eq] at enabled
        exact enabled.2
      simp only [ite_true]
      rw [stable_found old (rows cs) c.article cs.length ne]
      simp only [foundRule, comp, snd, state,
        Nat.unpair_pair, Option.map_some, Option.getD_some]

private def elimination : Scalar :=
  comp foundRule (comp (repeatStep stepElimination)
    (pair (pair fst (pair snd (lit 0))) (comp fst snd)))

/-- Takes the earlier marks and a length-bearing ordered row. The actual
numeric code yields zero or the first enabled nonzero rule code. -/
theorem elimination_eval (old : Nat) (cs : List Choice) :
    (Scalar.code elimination).eval (Nat.pair old (rows cs)) =
      Part.some (((cs.find? (enable old)).map Choice.article).getD 0) := by
  rw [Scalar.correct]
  apply congrArg Part.some
  simp only [elimination, comp, pair, fst, snd, lit, repeatStep, Nat.unpair_pair, rows_count]
  exact first_enabled _ _

private def priorityInputs : Scalar :=
  pair fst (pair (comp fst snd) (comp elimination (comp snd snd)))

private def selectRule : Scalar := comp rulePriority priorityInputs
private def selectionInput (hyp intro : Bool) (old : Nat) (cs : List Choice) : Nat :=
  Nat.pair (if hyp then 1 else 0)
    (Nat.pair (if intro then 1 else 0) (Nat.pair old (rows cs)))

/-- Runtime rows are consumed in their original source order. Hypothesis and
introduction retain priority over any enabled elimination. -/
theorem selectRule_eval (hyp intro : Bool) (old : Nat) (cs : List Choice) :
    (Scalar.code selectRule).eval (selectionInput hyp intro old cs) =
      Part.some (if hyp then 1 else if intro then 2
        else ((cs.find? (enable old)).map Choice.article).getD 0) := by
  have elim := Part.some_inj.mp
    ((Scalar.correct elimination (Nat.pair old (rows cs))).symm.trans (elimination_eval old cs))
  rw [Scalar.correct]
  have input : Scalar.value priorityInputs (selectionInput hyp intro old cs) =
      Nat.pair (if hyp then 1 else 0) (Nat.pair (if intro then 1 else 0)
        (((cs.find? (enable old)).map Choice.article).getD 0)) := by
    simp only [priorityInputs, selectionInput, pair, comp, fst, snd, Nat.unpair_pair, elim]
  apply congrArg Part.some
  rw [show Scalar.value selectRule (selectionInput hyp intro old cs) =
    Scalar.value rulePriority (Scalar.value priorityInputs (selectionInput hyp intro old cs)) by
      simp only [selectRule, comp], input]
  let selected := ((cs.find? (enable old)).map Choice.article).getD 0
  have proof := (Scalar.correct rulePriority
    (Nat.pair (if hyp then 1 else 0) (Nat.pair (if intro then 1 else 0) selected))).symm.trans
      (rulePriority_eval hyp intro selected)
  exact Part.some_inj.mp proof

private def testChoices : List Choice := [⟨3, 0, 0⟩, ⟨4, 1, 1⟩, ⟨5, 1, 1⟩]
-- This parameter bounds intermediate Nat values as well as the recursive depth.


open TypedSK (Ty)
open TypedSKProofSearch (Rule)
open P4WorldIndices (world numberedRule)
open private formulaIndex introFlag elimFlag readMark from WorldIndices

private def choiceRow (formulas : List Ty) (index : Nat) (goal domain : Ty) : Choice :=
  match formulaIndex formulas (.arr domain goal), formulaIndex formulas domain with
  | some arrow, some arg =>
    ⟨formulas.idxOf domain + 3, index * formulas.length + arrow.val,
      index * formulas.length + arg.val⟩
  | _, _ => ⟨0, 0, 0⟩

private theorem choice_ready (formulas : List Ty) (marks index : Nat) (goal domain : Ty) :
    enable marks (choiceRow formulas index goal domain) = elimFlag formulas marks index goal domain := by
  cases h : formulaIndex formulas (.arr domain goal) <;>
    cases k : formulaIndex formulas domain <;>
    simp [choiceRow, enable, elimFlag, readMark, h, k]

private theorem choice_value (formulas : List Ty) (marks index : Nat) (goal domain : Ty)
    (ready : elimFlag formulas marks index goal domain = true) :
    (choiceRow formulas index goal domain).article = formulas.idxOf domain + 3 := by
  cases h : formulaIndex formulas (.arr domain goal) <;>
    cases k : formulaIndex formulas domain <;>
    simp [choiceRow, elimFlag, readMark, h, k] at *

private theorem row_find (formulas domains : List Ty) (marks index : Nat) (goal : Ty) :
    (((domains.map (choiceRow formulas index goal)).find? (enable marks)).map Choice.article).getD 0 =
      ((domains.find? (elimFlag formulas marks index goal)).map
        (fun domain => formulas.idxOf domain + 3)).getD 0 := by
  induction domains with
  | nil => rfl
  | cons a rest ih =>
    simp only [List.map_cons, List.find?_cons, choice_ready]
    cases live : elimFlag formulas marks index goal a with
    | false => exact ih
    | true => exact choice_value formulas marks index goal a live

private def ruleNumber (formulas : List Ty) : Option Rule → Nat
  | none => 0
  | some .hyp => 1
  | some .intro => 2
  | some (.elim domain) => formulas.idxOf domain + 3

/-- Match the numerical object-code result to the exact original selected
rule on an encoded formula row. The rule is found by Code from earlier marks. -/
theorem actual_rule_eval (formulas : List Ty) (marks index : Nat) (goal : Ty) :
    (Scalar.code selectRule).eval (selectionInput (decide (goal ∈ world formulas index))
      (introFlag formulas marks index goal) marks (formulas.map (choiceRow formulas index goal))) =
      Part.some (ruleNumber formulas (numberedRule formulas marks index goal)) := by
  rw [selectRule_eval, row_find]
  unfold numberedRule
  by_cases hyp : goal ∈ world formulas index
  · simp [hyp, ruleNumber]
  · simp only [hyp, decide_false, Bool.false_eq_true, ite_false]
    cases h : introFlag formulas marks index goal
    · simp only [Bool.false_eq_true, ite_false]
      cases found : formulas.find? (elimFlag formulas marks index goal) <;> simp [ruleNumber]
    · simp [ruleNumber]



private theorem member_bit (formulas : List Ty) (index : Nat) (goal : Ty) (distinct : formulas.Nodup)
    (within : index < 2 ^ formulas.length) (found : goal ∈ formulas) :
    decide (goal ∈ world formulas index) = index.testBit (formulas.length - 1 - formulas.idxOf goal) := by
  induction formulas generalizing index with
  | nil => simp at found
  | cons a rest ih =>
    have absent := (List.nodup_cons.mp distinct).1
    have unique := (List.nodup_cons.mp distinct).2
    simp only [List.length_cons, Nat.add_sub_cancel, Nat.pow_succ, Nat.mul_two] at within ⊢
    by_cases same : goal = a
    · subst goal
      have absentWorld (n : Nat) : a ∉ world rest n := by
        intro member
        apply absent
        have sub : ∀ (xs : List Ty) (k : Nat), world xs k ⊆ xs := by
          intro xs
          induction xs with
          | nil => intro n t h; simp [world] at h
          | cons x xs ih =>
            intro n t h
            simp only [world] at h
            split at h
            · exact List.mem_cons_of_mem _ (ih _ h)
            · exact List.mem_cons.mpr ((List.mem_cons.mp h).imp id (fun h => ih _ h))
        exact sub rest n member
      simp only [List.idxOf_cons_self, Nat.sub_zero, world]
      split
      · rename_i low
        rw [Nat.testBit_lt_two_pow low, decide_eq_false (absentWorld _)]
      · rename_i hi
        rw [decide_eq_true (List.mem_cons_self)]
        exact (Nat.testBit_of_two_pow_le_and_two_pow_add_one_gt (by omega) (by rw [Nat.pow_succ, Nat.mul_two]; omega)).symm
    · have tail : goal ∈ rest := (List.mem_cons.mp found).resolve_left same
      have pos : rest.idxOf goal < rest.length := List.idxOf_lt_length_iff.mpr tail
      have minor : rest.length - 1 - rest.idxOf goal < rest.length := by omega
      simp only [List.idxOf_cons, beq_iff_eq, Ne.symm same, ite_false]
      rw [world]
      rw [show rest.length - (rest.idxOf goal + 1) = rest.length - 1 - rest.idxOf goal by omega]
      split
      · rename_i low
        exact ih index unique low tail
      · rename_i hi
        have low : index - 2 ^ rest.length < 2 ^ rest.length := by omega
        have sameMem : (goal ∈ a :: world rest (index - 2 ^ rest.length)) =
            (goal ∈ world rest (index - 2 ^ rest.length)) := propext (by simp [same])
        simp only [sameMem, ih _ unique low tail]
        conv_rhs => rw [show index = 2 ^ rest.length + (index - 2 ^ rest.length) by omega]
        rw [Nat.testBit_two_pow_add_gt minor]

private def introAddress (formulas : List Ty) (index : Nat) (goal : Ty) : Nat :=
  match goal with
  | .atom _ => 0
  | .arr domain result =>
    match formulaIndex formulas result with
    | none => 0
    | some i => (P4WorldIndices.mask formulas (domain :: world formulas index)
        * formulas.length + i.val) + 1

private def introRead (marks address : Nat) : Bool :=
  match address with
  | 0 => false
  | k + 1 => marks.testBit k

private theorem introRead_exact (formulas : List Ty) (marks index : Nat) (goal : Ty) :
    introRead marks (introAddress formulas index goal) = introFlag formulas marks index goal := by
  cases goal with
  | atom => rfl
  | arr a b =>
    simp only [introFlag, introAddress, readMark]
    cases formulaIndex formulas b <;> rfl

private def ruleInput (worldIndex bitIdx marks introIdx : Nat) (cs : List Choice) : Nat :=
  Nat.pair (Nat.pair worldIndex bitIdx) (Nat.pair (Nat.pair marks introIdx) (rows cs))

private def fromWorld : Scalar := comp getBit fst
private def introPair : Scalar := comp fst snd
private def readIntro : Scalar :=
  comp (choose snd (lit 0) (comp getBit (pair fst (comp pred snd)))) introPair
private def ruleArgs : Scalar :=
  pair fromWorld (pair readIntro (pair (comp fst introPair) (comp snd snd)))
private def runRule : Scalar := comp selectRule ruleArgs

private theorem readIntro_value (w j marks pos : Nat) (cs : List Choice) :
    Scalar.value readIntro (ruleInput w j marks pos cs) = if introRead marks pos then 1 else 0 := by
  cases pos with
  | zero => simp [readIntro, introPair, ruleInput, comp, choose, fst, snd, lit, introRead]
  | succ pos =>
    simp [readIntro, introPair, ruleInput, comp, choose, fst, snd, pair, bit_value, pred, introRead]
    rfl

private theorem ruleArgs_exact (w j marks pos : Nat) (cs : List Choice) :
    Scalar.value ruleArgs (ruleInput w j marks pos cs) =
      selectionInput (w.testBit j) (introRead marks pos) marks cs := by
  have x := readIntro_value w j marks pos cs
  simp only [ruleInput] at x
  simp only [ruleArgs, pair, selectionInput, fromWorld, introPair,
    comp, fst, snd, ruleInput, Nat.unpair_pair, bit_value, x]

/-- A fixed object program reads the world bit, resolves a possible introduction
address and inspects all old elimination premises in the supplied row. -/
theorem encoded_rule (formulas : List Ty) (marks index : Nat) (goal : Ty)
    (distinct : formulas.Nodup) (within : index < 2 ^ formulas.length) (found : goal ∈ formulas) :
    (Scalar.code runRule).eval (ruleInput index (formulas.length - 1 - formulas.idxOf goal)
      marks (introAddress formulas index goal) (formulas.map (choiceRow formulas index goal))) =
      Part.some (ruleNumber formulas (numberedRule formulas marks index goal)) := by
  have input := ruleArgs_exact index (formulas.length - 1 - formulas.idxOf goal)
    marks (introAddress formulas index goal) (formulas.map (choiceRow formulas index goal))
  rw [← member_bit formulas index goal distinct within found, introRead_exact] at input
  rw [Scalar.correct]
  have prior := actual_rule_eval formulas marks index goal
  rw [Scalar.correct] at prior
  have connection (x : Nat) : Scalar.value runRule x = Scalar.value selectRule (Scalar.value ruleArgs x) :=
    by simp only [runRule, comp]
  rw [connection, input, prior]


private def a : Ty := .atom 0
private def b : Ty := .atom 1
private def ab : Ty := .arr a b
private def abc : List Ty := [a, b, ab]

private def runOnFormula (marks index : Nat) (goal : Ty) : Option Nat :=
  Code.evaln (2 ^ 4096) (Scalar.code runRule)
    (ruleInput index (abc.length - 1 - abc.idxOf goal) marks
      (introAddress abc index goal) (abc.map (choiceRow abc index goal)))



private structure Slot where
  address : Nat
  world : Nat
  hypothesisBit : Nat
  introAddress : Nat
  elimination : List Choice

private def Slot.encode (s : Slot) : Nat :=
  Nat.pair s.address (Nat.pair (Nat.pair s.world s.hypothesisBit)
    (Nat.pair s.introAddress (rows s.elimination)))

private def Slot.read (bits : Nat) (s : Slot) : Nat :=
  Scalar.value runRule (ruleInput s.world s.hypothesisBit bits s.introAddress s.elimination)

private def slotList : List Slot → Nat
  | [] => 0
  | s :: ss => consNum s.encode (slotList ss)

private theorem slot_count (ss : List Slot) : (slotList ss).unpair.1 = ss.length := by
  induction ss with
  | nil => rfl
  | cons s ss ih => simp [slotList, consNum, ih]

private theorem slot_head (s : Slot) (ss : List Slot) :
    headNum (slotList (s :: ss)) = s.encode := by
  simp [slotList, consNum, headNum]

private theorem slot_tail (s : Slot) (ss : List Slot) :
    tailNum (slotList (s :: ss)) = slotList ss := by
  simp [slotList, consNum, tailNum, Nat.pair_unpair]

private def roundState (old pending acc : Nat) : Nat := Nat.pair old (Nat.pair pending acc)

private def remainingSlots : Scalar := comp fst snd
private def currentSlot : Scalar := head remainingSlots
private def slotAddress : Scalar := comp fst currentSlot
private def slotDetails : Scalar := comp snd currentSlot
private def accumulated : Scalar := comp snd snd
private def runSlot : Scalar :=
  comp runRule (pair (comp fst slotDetails)
    (pair (pair fst (comp fst (comp snd slotDetails))) (comp snd (comp snd slotDetails))))
private def slotBit : Scalar := comp getBit (pair accumulated slotAddress)
private def nextBit : Scalar := comp powerOfTwo slotAddress
private def keepAcc : Scalar := choose runSlot accumulated (add accumulated nextBit)
private def nextAcc : Scalar := choose slotBit keepAcc accumulated
private def stepRound : Scalar := pair fst (pair (tail remainingSlots) nextAcc)

private def Slot.apply (old acc : Nat) (s : Slot) : Nat :=
  if acc.testBit s.address || s.read old == 0 then acc else acc + 2 ^ s.address

private theorem stepRound_exact (old acc : Nat) (s : Slot) (ss : List Slot) :
    Scalar.value stepRound (roundState old (slotList (s :: ss)) acc) =
      roundState old (slotList ss) (s.apply old acc) := by
  let input := roundState old (slotList (s :: ss)) acc
  have slot : Scalar.value currentSlot input = s.encode := by
    simp [currentSlot, remainingSlots, comp, fst, snd, head_value, input, roundState, slot_head]
  have scan : Scalar.value runSlot input = s.read old := by
    simp only [runSlot, slotDetails, comp, pair, fst, snd, slot, Slot.encode, Nat.unpair_pair]
    simp only [input, roundState, Slot.read, ruleInput, Nat.unpair_pair]
  have addr : Scalar.value slotAddress input = s.address := by
    simp only [slotAddress, comp, fst, slot, Slot.encode, Nat.unpair_pair]
  have prior : Scalar.value accumulated input = acc := by
    simp only [accumulated, comp, snd, input, roundState, Nat.unpair_pair]
  have tested : Scalar.value slotBit input = if acc.testBit s.address then 1 else 0 := by
    simp only [slotBit, comp, pair, prior, addr, bit_value]
  have weight : Scalar.value nextBit input = 2 ^ s.address := by
    simp only [nextBit, comp, addr, power_value]
  have next : Scalar.value nextAcc input = s.apply old acc := by
    simp only [nextAcc, keepAcc, choose, tested, scan, add_value, prior, weight, Slot.apply]
    cases acc.testBit s.address <;> simp
  have rest : Scalar.value (tail remainingSlots) input = slotList ss := by
    simp [tail_value, remainingSlots, comp, fst, snd, input, roundState, slot_tail]
  change Scalar.value stepRound input = _
  simp only [stepRound, pair, next, rest]
  simp only [input, roundState, fst, Nat.unpair_pair]

private def executeRound : Scalar :=
  comp accumulated (comp (repeatStep stepRound)
    (pair (pair fst (pair snd fst)) (comp fst snd)))

private theorem round_fold (old acc : Nat) (ss : List Slot) :
    Scalar.value accumulated (((Scalar.value stepRound)^[ss.length]) (roundState old (slotList ss) acc)) =
      ss.foldl (Slot.apply old) acc := by
  induction ss generalizing acc with
  | nil => simp [accumulated, comp, snd, roundState]
  | cons s ss ih =>
    simp only [List.length_cons, Function.iterate_succ_apply, stepRound_exact, List.foldl_cons]
    exact ih _

theorem round_eval (old : Nat) (ss : List Slot) :
    (Scalar.code executeRound).eval (Nat.pair old (slotList ss)) =
      Part.some (ss.foldl (Slot.apply old) old) := by
  rw [Scalar.correct]
  apply congrArg Part.some
  simp only [executeRound, comp, pair, fst, snd, repeatStep, Nat.unpair_pair, slot_count]
  exact round_fold _ _ _

#print axioms round_eval

private def firstSlot : Slot := ⟨0, 1, 0, 0, []⟩
private def secondSlot : Slot := ⟨1, 0, 0, 1, []⟩
private def runOnSlots (marks : Nat) (ss : List Slot) : Option Nat :=
  Code.evaln (2 ^ 8192) (Scalar.code executeRound) (Nat.pair marks (slotList ss))

-- Slot two depends on bit zero. It cannot use the mark just added by slot one.
#eval runOnSlots 0 [firstSlot, secondSlot]
#eval runOnSlots 1 [firstSlot, secondSlot]
#eval runOnSlots 0 [secondSlot, firstSlot]
#eval runOnSlots 8 [firstSlot, firstSlot]
#eval runOnSlots 7 []


private theorem slot_sets (acc pos : Nat) (empty : acc.testBit pos = false) :
    acc + 2 ^ pos = acc ||| 2 ^ pos := by
  let d := 2 ^ pos
  have div := Nat.mod_add_div acc d
  have small : acc % d < 2 ^ pos := Nat.mod_lt _ (Nat.two_pow_pos _)
  have even : (acc / d) % 2 = 0 := by
    rw [Nat.testBit_eq_decide_div_mod_eq, decide_eq_false_iff_not] at empty
    change ¬ (acc / d) % 2 = 1 at empty
    have bound := Nat.mod_lt (acc / d) (by decide : 0 < 2)
    omega
  have place : acc = 2 ^ pos * (2 * (acc / d / 2)) + acc % d := by
    have split := Nat.mod_add_div (acc / d) 2
    rw [even, Nat.zero_add] at split
    rw [split, Nat.add_comm]
    exact div.symm
  apply Nat.eq_of_testBit_eq
  intro j
  rw [Nat.testBit_or, place, show 2 ^ pos * (2 * (acc / d / 2)) + acc % d + 2 ^ pos =
    2 ^ pos * (2 * (acc / d / 2) + 1) + acc % d by ring]
  rw [Nat.testBit_two_pow_mul_add _ small, Nat.testBit_two_pow_mul_add _ small]
  by_cases low : j < pos
  · simp [low, Nat.testBit_two_pow_of_ne (by omega : pos ≠ j)]
  · by_cases equal : j = pos
    · subst j
      simp [Nat.testBit_eq_decide_div_mod_eq]
    · have greater : pos < j := by omega
      have ind : j - pos = (j - pos - 1) + 1 := by omega
      simp only [low, ite_false, Nat.testBit_two_pow_of_ne (Ne.symm equal), Bool.or_false]
      rw [ind, Nat.testBit_add_one, Nat.testBit_add_one]
      congr 1
      omega

private def fires (old : Nat) (s : Slot) : Bool := decide (s.read old ≠ 0)

private theorem fold_reads (old acc : Nat) (ss : List Slot) (position : Nat) :
    (ss.foldl (Slot.apply old) acc).testBit position =
      (acc.testBit position || ss.any fun s => s.address == position && fires old s) := by
  induction ss generalizing acc with
  | nil => simp
  | cons s ss ih =>
    rw [List.foldl_cons, ih, List.any_cons]
    unfold Slot.apply
    by_cases existsBit : acc.testBit s.address = true
    · by_cases atSlot : s.address = position
      · subst position
        simp [existsBit]
      · have diff : (s.address == position) = false := beq_eq_false_iff_ne.mpr atSlot
        simp [existsBit, diff]
    · have missing : acc.testBit s.address = false := Bool.eq_false_of_not_eq_true existsBit
      by_cases no : s.read old = 0
      · simp [no, fires]
      · have different : (s.read old == 0) = false := beq_eq_false_iff_ne.mpr no
        simp only [missing, different, Bool.or_false, Bool.false_eq_true, ite_false]
        rw [slot_sets _ _ missing, Nat.testBit_or, Nat.testBit_two_pow]
        by_cases eq : s.address = position
        · subst position
          simp [fires, no]
        · have diff : (s.address == position) = false := beq_eq_false_iff_ne.mpr eq
          simp [fires, no, eq, diff]

#print axioms fold_reads

private def makeSlot (formulas : List Ty) (i : Nat) : Slot :=
  let worldIndex := i / formulas.length
  let goal := formulas[i % formulas.length]?.getD (.atom 0)
  ⟨i, worldIndex, formulas.length - 1 - formulas.idxOf goal,
    introAddress formulas worldIndex goal, formulas.map (choiceRow formulas worldIndex goal)⟩

private def describes (formulas : List Ty) : List Slot :=
  (List.range (2 ^ formulas.length * formulas.length)).map (makeSlot formulas)

private theorem described_address (formulas : List Ty) (slot : Slot) (h : slot ∈ describes formulas) :
    ∃ i, i < 2 ^ formulas.length * formulas.length ∧ slot = makeSlot formulas i := by
  obtain ⟨i, fits, rfl⟩ := List.mem_map.mp h
  exact ⟨i, List.mem_range.mp fits, rfl⟩

private theorem numeric_enabled {formulas : List Ty} (unique : formulas.Nodup)
    (marks index : Nat) (inRange : index < 2 ^ formulas.length * formulas.length) :
    fires marks (makeSlot formulas index) =
      (numberedRule formulas marks (index / formulas.length)
        (formulas[index % formulas.length]?.getD (.atom 0))).isSome := by
  have positive : 0 < formulas.length := by
    by_contra hz
    have z : formulas.length = 0 := by omega
    simp [z] at inRange
  have context : index / formulas.length < 2 ^ formulas.length :=
    Nat.div_lt_of_lt_mul (by simpa only [Nat.mul_comm] using inRange)
  let formula : Fin formulas.length := ⟨index % formulas.length, Nat.mod_lt _ positive⟩
  have projection : (formulas[index % formulas.length]?.getD (.atom 0)) = formulas.get formula := by
    simp [formula, List.getElem?_eq_getElem (Nat.mod_lt index positive)]
  have goalMem : formulas[index % formulas.length]?.getD (.atom 0) ∈ formulas := by
    rw [projection]
    exact List.get_mem formulas formula
  have h := encoded_rule formulas marks (index / formulas.length)
    (formulas[index % formulas.length]?.getD (.atom 0)) unique context goalMem
  rw [Scalar.correct] at h
  have reads : (makeSlot formulas index).read marks =
      ruleNumber formulas (numberedRule formulas marks (index / formulas.length)
        (formulas[index % formulas.length]?.getD (.atom 0))) := Part.some_inj.mp h
  rw [fires, reads]
  cases chosen : numberedRule formulas marks (index / formulas.length)
    (formulas[index % formulas.length]?.getD (.atom 0)) with
  | none => rfl
  | some kind => cases kind <;> simp [ruleNumber]

/-- The fixed all-row code preserves every old mark and sets exactly the marks
selected by the original ordered rules at the given earlier bitmap. -/
theorem all_rows_eval (formulas : List Ty) (marks : Nat) :
    (Scalar.code executeRound).eval (Nat.pair marks (slotList (describes formulas))) =
      Part.some ((describes formulas).foldl (Slot.apply marks) marks) := round_eval _ _

theorem all_rows_read (formulas : List Ty) (unique : formulas.Nodup) (marks pos : Nat) :
    (((describes formulas).foldl (Slot.apply marks) marks).testBit pos) =
      (marks.testBit pos || if pos < 2 ^ formulas.length * formulas.length then
         (numberedRule formulas marks (pos / formulas.length)
            (formulas[pos % formulas.length]?.getD (.atom 0))).isSome
       else false) := by
  rw [fold_reads]
  congr 1
  apply Bool.eq_iff_iff.mpr
  rw [List.any_eq_true]
  by_cases inside : pos < 2 ^ formulas.length * formulas.length
  · simp only [inside, ite_true]
    constructor
    · rintro ⟨slot, mem, flag⟩
      obtain ⟨i, fits, rfl⟩ := described_address _ _ mem
      have equal : i = pos := by
        simpa [makeSlot] using (Bool.and_eq_true_iff.mp flag).1
      subst i
      exact (numeric_enabled unique _ _ fits).symm ▸ (Bool.and_eq_true_iff.mp flag).2
    · intro h
      refine ⟨makeSlot formulas pos, List.mem_map.mpr ⟨pos, List.mem_range.mpr inside, rfl⟩, ?_⟩
      simp [show (makeSlot formulas pos).address = pos from rfl, numeric_enabled unique _ _ inside, h]
  · simp only [inside, ite_false, Bool.false_eq_true, iff_false]
    rintro ⟨slot, mem, flag⟩
    obtain ⟨i, fits, rfl⟩ := described_address _ _ mem
    have equal : i = pos := by
      simpa [makeSlot] using (Bool.and_eq_true_iff.mp flag).1
    exact inside (equal ▸ fits)

#print axioms all_rows_read

open P4WorldIndices (markedStates packedRound state_reads_original packedRound_reads)
open private states rule? marked marked_append sift state_count
  from D5.S0.Rewriting.TypedSKProofSearch
open private roundFlags setMarks setMarks_reads deduplicated from WorldIndices

private theorem slot_state (formulas : List Ty) (i : Fin (states formulas).length) :
    (states formulas).get i =
      (world formulas (i.val / formulas.length), formulas[i.val % formulas.length]?.getD (.atom 0)) := by
  have inRange : i.val < 2 ^ formulas.length * formulas.length := by
    simpa only [state_count] using (show i.val < (states formulas).length from i.isLt)
  have positive : 0 < formulas.length := by
    by_contra hz
    have z : formulas.length = 0 := by omega
    simp [z] at inRange
  have context : i.val / formulas.length < 2 ^ formulas.length :=
    Nat.div_lt_of_lt_mul (by simpa only [Nat.mul_comm] using inRange)
  let goal : Fin formulas.length := ⟨i.val % formulas.length, Nat.mod_lt _ positive⟩
  have addr : i.val / formulas.length * formulas.length + goal.val = i.val := by
    have split := Nat.mod_add_div i.val formulas.length
    change i.val / formulas.length * formulas.length + i.val % formulas.length = i.val
    rw [Nat.mul_comm (i.val / formulas.length), Nat.add_comm]
    exact split
  obtain ⟨fits, h⟩ := state_reads_original formulas (i.val / formulas.length) goal context
  simp only [addr] at h
  have goalExact :
      formulas[i.val % formulas.length]?.getD (.atom 0) = formulas.get goal := by
    simp [goal, List.getElem?_eq_getElem (Nat.mod_lt i.val positive)]
  change (states formulas)[i.val] = _
  simpa only [goalExact] using h

private theorem markedStates_outside (formulas : List Ty) (table : List TypedSKProofSearch.Entry)
    (p : Nat) (absent : (states formulas).length ≤ p) :
    (markedStates formulas table).testBit p = false := by
  have fold (indices : List (Fin (states formulas).length))
      (flags : Fin (states formulas).length → Bool) (x : Nat) (no : x.testBit p = false) :
      (setMarks flags indices x).testBit p = false := by
    induction indices generalizing x with
    | nil => exact no
    | cons i rest ih =>
      apply ih
      have note : i.val ≠ p := by have bound := i.isLt; omega
      cases fire : flags i <;> simp [fire, note, no]
  exact fold _ _ 0 (by simp)

private def numericUpdate (formulas : List Ty) (marks : Nat) : Nat :=
  (describes formulas).foldl (Slot.apply marks) marks

/-- Starting from the exact bitmap of the source table, a whole object round
agrees at every address with the original synchronous candidate scan. -/
theorem update_exact (formulas : List Ty) (distinct : formulas.Nodup)
    (table : List TypedSKProofSearch.Entry)
    (inTable : ∀ e ∈ table, e.1.2 ∈ formulas) :
    numericUpdate formulas (markedStates formulas table) = packedRound formulas table (states formulas) := by
  apply Nat.eq_of_testBit_eq
  intro p
  unfold numericUpdate
  rw [all_rows_read formulas distinct]
  by_cases fits : p < (states formulas).length
  · let i : Fin (states formulas).length := ⟨p, fits⟩
    have size : p < 2 ^ formulas.length * formulas.length := state_count formulas ▸ fits
    have layout := slot_state formulas i
    have operand : (numberedRule formulas (markedStates formulas table) (p / formulas.length)
        (formulas[p % formulas.length]?.getD (.atom 0))).isSome =
        (rule? formulas table ((states formulas).get i)).isSome := by
      rw [layout]
      exact congrArg Option.isSome (P4WorldIndices.numberedRule_exact formulas table inTable _ (Nat.div_lt_of_lt_mul
        (by simpa only [Nat.mul_comm] using size)) _)
    have readback : (packedRound formulas table (states formulas)).testBit p =
        ((markedStates formulas table).testBit p
         || (rule? formulas table ((states formulas).get i)).isSome) := by
      unfold packedRound
      rw [show p = i.val from rfl, setMarks_reads]
      simp [roundFlags]
    rw [ite_eq_left size, operand, readback]
  · have exceeds : (states formulas).length ≤ p := Nat.le_of_not_gt fits
    have noState : ¬ p < 2 ^ formulas.length * formulas.length := by simpa only [state_count] using fits
    rw [ite_eq_right noState, Bool.or_false, markedStates_outside _ _ _ exceeds]
    unfold packedRound
    have fold (xs : List (Fin (states formulas).length)) (bits : Nat)
        (external : bits.testBit p = false) :
        (setMarks (roundFlags formulas table (states formulas)) xs bits).testBit p = false := by
      induction xs generalizing bits with
      | nil => exact external
      | cons j rest ih =>
        apply ih
        have notSame : j.val ≠ p := by have fit := j.isLt; omega
        cases mark : roundFlags formulas table (states formulas) j <;>
          simp [mark, notSame, external]
    exact (fold _ _ (markedStates_outside _ _ _ exceeds)).symm

#print axioms update_exact

private def repeatRound : Scalar := pair (comp executeRound arg) snd
private def boundedRounds : Scalar :=
  comp fst (comp (repeatStep repeatRound) (pair fst snd))

/-- The count and all rows are input data. The same round code is reused
without encoding the requested number of rounds as syntax. -/
theorem iterate_round_eval (initial n : Nat) (formulas : List Ty) :
    (Scalar.code boundedRounds).eval (Nat.pair (Nat.pair initial (slotList (describes formulas))) n) =
      Part.some (((numericUpdate formulas)^[n]) initial) := by
  have roundStep (marks : Nat) : Scalar.value repeatRound
        (Nat.pair marks (slotList (describes formulas))) =
      Nat.pair (numericUpdate formulas marks) (slotList (describes formulas)) := by
    have update := Part.some_inj.mp ((Scalar.correct executeRound
      (Nat.pair marks (slotList (describes formulas)))).symm.trans (all_rows_eval formulas marks))
    simp only [repeatRound, pair, comp, arg, id_eq, snd, Nat.unpair_pair, update, numericUpdate]
  have loop (k : Nat) : ((Scalar.value repeatRound)^[k])
        (Nat.pair initial (slotList (describes formulas))) =
      Nat.pair (((numericUpdate formulas)^[k]) initial) (slotList (describes formulas)) := by
    induction k with
    | zero => rfl
    | succ k ih => rw [Function.iterate_succ_apply', ih, roundStep, Function.iterate_succ_apply']
  rw [Scalar.correct]
  apply congrArg Part.some
  simp only [boundedRounds, comp, fst, snd, repeatStep, Nat.unpair_pair, pair, loop]

#print axioms iterate_round_eval

open private saturate discard state_formula sift_mem marked_iff
  from D5.S0.Rewriting.TypedSKProofSearch

private theorem marksOutside (formulas : List Ty)
    (flags : Fin (states formulas).length → Bool) (p : Nat) (above : (states formulas).length ≤ p)
    (xs : List (Fin (states formulas).length)) (bits : Nat) (empty : bits.testBit p = false) :
    (setMarks flags xs bits).testBit p = false := by
  induction xs generalizing bits with
  | nil => exact empty
  | cons j rest ih =>
    apply ih
    have distinct : j.val ≠ p := by have fit := j.isLt; omega
    cases mark : flags j <;> simp [mark, distinct, empty]

private theorem gather_eq (formulas : List Ty) (table : List TypedSKProofSearch.Entry)
    (pending : List TypedSKProofSearch.State) :
    packedRound formulas table pending = markedStates formulas (sift formulas table pending ++ table) := by
  apply Nat.eq_of_testBit_eq
  intro p
  by_cases h : p < (states formulas).length
  · let i : Fin (states formulas).length := ⟨p,h⟩
    change (packedRound formulas table pending).testBit i.val =
      (markedStates formulas (sift formulas table pending ++ table)).testBit i.val
    rw [packedRound_reads, P4WorldIndices.markedStates_reads]
  · have bound := Nat.le_of_not_gt h
    rw [markedStates_outside _ _ _ bound]
    unfold packedRound
    exact marksOutside _ _ _ bound _ _ (markedStates_outside _ _ _ bound)

private def Covers (formulas : List Ty) (pending : List TypedSKProofSearch.State)
    (table : List TypedSKProofSearch.Entry) :=
  ∀ s ∈ states formulas, s ∈ pending ∨ marked table s = true

private theorem update_pending (formulas : List Ty) (unique : formulas.Nodup)
    (pending : List TypedSKProofSearch.State) (table : List TypedSKProofSearch.Entry)
    (inTable : ∀ e ∈ table, e.1.2 ∈ formulas)
    (covers : Covers formulas pending table) :
    numericUpdate formulas (markedStates formulas table) =
      markedStates formulas (sift formulas table pending ++ table) := by
  rw [← gather_eq, update_exact formulas unique table inTable]
  apply Nat.eq_of_testBit_eq
  intro p
  by_cases h : p < (states formulas).length
  · let i : Fin (states formulas).length := ⟨p,h⟩
    change (packedRound formulas table (states formulas)).testBit i.val =
      (packedRound formulas table pending).testBit i.val
    unfold packedRound
    rw [setMarks_reads, setMarks_reads, P4WorldIndices.markedStates_reads]
    let s := (states formulas).get i
    have present : s ∈ states formulas := List.get_mem _ _
    rcases covers s present with remain | old
    · simp only [List.mem_finRange, decide_true, Bool.true_and, roundFlags]
      change (marked table s || (decide (s ∈ states formulas) && (rule? formulas table s).isSome)) =
        (marked table s || (decide (s ∈ pending) && (rule? formulas table s).isSome))
      simp only [decide_eq_true present, decide_eq_true remain]
    · change (marked table s || _) = (marked table s || _)
      rw [old]
      rfl
  · let bound := Nat.le_of_not_gt h
    have old := markedStates_outside formulas table p bound
    unfold packedRound
    rw [marksOutside _ _ _ bound _ _ old, marksOutside _ _ _ bound _ _ old]

private theorem saturation_marks (formulas : List Ty) (unique : formulas.Nodup)
    (fuel : Nat) (pending : List TypedSKProofSearch.State) (table : List TypedSKProofSearch.Entry)
    (domain : ∀ s ∈ pending, s ∈ states formulas)
    (inTable : ∀ e ∈ table, e.1.2 ∈ formulas)
    (covers : Covers formulas pending table) :
    ((numericUpdate formulas)^[fuel]) (markedStates formulas table) =
      markedStates formulas (saturate formulas fuel pending table) := by
  induction fuel generalizing pending table with
  | zero => rfl
  | succ k ih =>
    rw [Function.iterate_succ_apply, update_pending formulas unique pending table inTable covers, saturate]
    cases pick : sift formulas table pending with
    | nil =>
      simp only [List.nil_append]
      have fixed : numericUpdate formulas (markedStates formulas table) = markedStates formulas table := by
        rw [update_pending formulas unique pending table inTable covers, pick]
        rfl
      have stable (n : Nat) : ((numericUpdate formulas)^[n]) (markedStates formulas table) =
          markedStates formulas table := by
        induction n with
        | zero => rfl
        | succ a rep => rw [Function.iterate_succ_apply', rep, fixed]
      exact stable k
    | cons first rest =>
      apply ih
      · intro s hs
        exact domain s (List.mem_filter.mp hs).1
      · intro e he
        rcases List.mem_append.mp he with added | old
        · have fresh : e ∈ sift formulas table pending := by simpa only [pick] using added
          exact state_formula (domain e.1 (sift_mem fresh).1)
        · exact inTable e old
      · intro s hs
        rcases covers s hs with wasPending | markedOld
        · cases new : marked (first :: rest) s with
          | false => exact Or.inl (List.mem_filter.mpr ⟨wasPending, by simp [new]⟩)
          | true => exact Or.inr (marked_iff.mpr (marked_append.mpr (Or.inl (marked_iff.mp new))))
        · exact Or.inr (marked_iff.mpr (marked_append.mpr (Or.inr (marked_iff.mp markedOld))))

/-- Running the fixed object iterator on the exact supplied formula rows
computes the frozen trace's complete set of obtained states. -/
theorem frozen_trace_bitmap (context : List Ty) (goal : Ty) :
    let formulas := TypedSKProofSearch.formulas context goal
    (Scalar.code boundedRounds).eval
        (Nat.pair (Nat.pair 0 (slotList (describes formulas))) (2 ^ formulas.length * formulas.length)) =
      Part.some (markedStates formulas (TypedSKProofSearch.trace context goal)) := by
  intro formulas
  have unique : formulas.Nodup := by
    unfold formulas TypedSKProofSearch.formulas
    exact deduplicated _
  rw [iterate_round_eval]
  apply congrArg Part.some
  have empty : markedStates formulas [] = 0 := by
    apply Nat.eq_of_testBit_eq
    intro p
    by_cases inside : p < (states formulas).length
    · let i : Fin (states formulas).length := ⟨p,inside⟩
      change (markedStates formulas []).testBit i.val = _
      rw [P4WorldIndices.markedStates_reads]
      simp only [marked, List.any_nil, Nat.zero_testBit]
    · exact (markedStates_outside _ _ _ (Nat.le_of_not_gt inside)).trans (Nat.zero_testBit p).symm
  rw [← empty]
  exact saturation_marks formulas unique _ (states formulas) [] (fun _ h => h) (by simp) (fun _ hs => Or.inl hs)

#print axioms frozen_trace_bitmap

open P4WorldIndices (mask mask_fits decode_mask)
open private input_mem from D5.S0.Rewriting.TypedSKProofSearch

private def rootInputs : Scalar := pair (comp boundedRounds fst) snd
private def decideRoot : Scalar := comp getBit rootInputs

/-- The frozen projected assumptions and goal select a single bit in the exact
result of the fixed numeric search. The descriptor table is still supplied. -/
theorem frozen_root_decision (context : List Ty) (goal : Ty) :
    let formulas := TypedSKProofSearch.formulas context goal
    (Scalar.code decideRoot).eval
      (Nat.pair (Nat.pair (Nat.pair 0 (slotList (describes formulas)))
        (2 ^ formulas.length * formulas.length))
        (mask formulas context * formulas.length + formulas.idxOf goal)) =
      Part.some (if TypedSKProofSearch.search context goal then 1 else 0) := by
  intro formulas
  let w := mask formulas context
  have present : goal ∈ formulas := input_mem (List.mem_cons_self)
  let t : Fin formulas.length := ⟨formulas.idxOf goal, List.idxOf_lt_length_of_mem present⟩
  obtain ⟨h, reads⟩ := state_reads_original formulas w t (mask_fits formulas context)
  let i : Fin (states formulas).length := ⟨w * formulas.length + t.val, h⟩
  have selected : (states formulas).get i = (TypedSKProofSearch.project formulas context, goal) := by
    change (states formulas)[i.val] = _
    have typeReads : formulas.get t = goal := List.getElem_idxOf t.isLt
    simpa only [i, w, decode_mask, typeReads] using reads
  have searchBit : (markedStates formulas (TypedSKProofSearch.trace context goal)).testBit i.val =
      TypedSKProofSearch.search context goal := by
    rw [P4WorldIndices.markedStates_reads, selected]
    rfl
  have rounds : Scalar.value boundedRounds
      (Nat.pair (Nat.pair 0 (slotList (describes formulas))) (2 ^ formulas.length * formulas.length)) =
      markedStates formulas (TypedSKProofSearch.trace context goal) := Part.some_inj.mp
    ((Scalar.correct boundedRounds _).symm.trans (frozen_trace_bitmap context goal))
  rw [Scalar.correct]
  simp only [decideRoot, rootInputs, comp, pair, fst, snd, Nat.unpair_pair, rounds]
  have rootBit := bit_value (markedStates formulas (TypedSKProofSearch.trace context goal)) i.val
  rw [searchBit] at rootBit
  exact congrArg Part.some rootBit

#print axioms frozen_root_decision

end D5.S0.Rewriting.P4AddressCode
