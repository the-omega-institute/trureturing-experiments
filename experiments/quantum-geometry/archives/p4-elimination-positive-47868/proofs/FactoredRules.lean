import BitmapRoundCode
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4FactoredRules

open TypedSK (Ty)
open P4WorldIndices (mask world numberedRule)
open private formulaIndex from WorldIndices
open private member_bit powerOfTwo power_value getBit bit_value multiply Choice Choice.mk choiceRow from BitmapRoundCode
open private D5.S0.Rewriting.P4AddressCode.introAddress from BitmapRoundCode
open private Scalar Scalar.code Scalar.value Scalar.correct lit fst snd comp pair choose
  sub sub_value add add_value from D5.S0.Rewriting.TypedSKRunCode
open Nat.Partrec (Code)

private theorem mask_ext (formulas context other : List Ty)
    (agreement : ∀ t ∈ formulas, t ∈ context ↔ t ∈ other) :
    mask formulas context = mask formulas other := by
  induction formulas with
  | nil => rfl
  | cons a rest ih =>
    rw [mask, mask, ih (fun t ht => agreement t (List.mem_cons_of_mem a ht))]
    by_cases member : a ∈ context
    · simp [member, (agreement a List.mem_cons_self).mp member]
    · have missing : a ∉ other := fun h => member ((agreement a List.mem_cons_self).mpr h)
      simp [member, missing]

private theorem world_subset (formulas : List Ty) (i : Nat) : world formulas i ⊆ formulas := by
  induction formulas generalizing i with
  | nil => simp [world]
  | cons a rest ih =>
    intro t ht
    change t ∈ (if i < 2 ^ rest.length then world rest i else
      a :: world rest (i - 2 ^ rest.length)) at ht
    split at ht
    · exact List.mem_cons_of_mem _ (ih _ ht)
    · rcases List.mem_cons.mp ht with rfl | ht
      · exact List.mem_cons_self
      · exact List.mem_cons_of_mem _ (ih _ ht)

private theorem mask_world (formulas : List Ty) (w : Nat)
    (unique : formulas.Nodup) (bound : w < 2 ^ formulas.length) :
    mask formulas (world formulas w) = w := by
  induction formulas generalizing w with
  | nil => simp [mask] at ⊢; simp at bound; omega
  | cons a rest ih =>
    obtain ⟨fresh, tail⟩ := List.nodup_cons.mp unique
    simp only [List.length_cons, Nat.pow_succ, Nat.mul_two] at bound
    by_cases low : w < 2 ^ rest.length
    · have missing : a ∉ world rest w := fun h => fresh (world_subset rest w h)
      simp [world, low, mask, missing, ih w tail low]
    · have high : w - 2 ^ rest.length < 2 ^ rest.length := by omega
      have same : mask rest (a :: world rest (w - 2 ^ rest.length)) =
          mask rest (world rest (w - 2 ^ rest.length)) := by
        apply mask_ext
        intro t ht
        have different : t ≠ a := fun eq => fresh (eq ▸ ht)
        simp [different]
      simp only [world, ite_eq_right low, mask, List.mem_cons_self, ite_true, same, ih _ tail high]
      omega

private theorem mask_add (a : Ty) (xs context : List Ty) (absent : a ∉ context)
    (nodup : xs.Nodup) (present : a ∈ xs) :
    mask xs (a :: context) = mask xs context + 2 ^ (xs.length - 1 - xs.idxOf a) := by
  induction xs with
  | nil => simp at present
  | cons c cs tail =>
    obtain ⟨fresh, distinct⟩ := List.nodup_cons.mp nodup
    by_cases same : c = a
    · subst c
      have sameTail : mask cs (a :: context) = mask cs context := by
        apply mask_ext
        intro t ht
        have different : t ≠ a := fun eq => fresh (eq ▸ ht)
        simp [different]
      simp [mask, absent, sameTail]
    · have mem : a ∈ cs := (List.mem_cons.mp present).resolve_left (Ne.symm same)
      have shift : (c :: cs).length - 1 - (c :: cs).idxOf a =
          cs.length - 1 - cs.idxOf a := by
        simp [same]
        omega
      simp only [shift, mask, List.mem_cons, same, false_or, tail distinct mem]
      omega

/-- Insert one already-indexed formula by setting its bit in the original
world ordering. The address calculation uses no separately encoded world list. -/
theorem insert_world (formulas : List Ty) (w : Nat) (a : Ty)
    (unique : formulas.Nodup) (bound : w < 2 ^ formulas.length) (present : a ∈ formulas) :
    mask formulas (a :: world formulas w) =
      if w.testBit (formulas.length - 1 - formulas.idxOf a) then w
      else w + 2 ^ (formulas.length - 1 - formulas.idxOf a) := by
  rw [← member_bit formulas w a unique bound present]
  by_cases resident : a ∈ world formulas w
  · simp only [decide_eq_true resident]
    calc
      _ = mask formulas (world formulas w) := by
        apply mask_ext
        intro t _
        simp only [List.mem_cons]
        exact or_iff_right_of_imp (fun h => h ▸ resident)
      _ = w := mask_world formulas w unique bound
  · rw [decide_eq_false resident]
    simp only [Bool.false_eq_true, ite_false, mask_add a formulas _ resident unique present,
      mask_world formulas w unique bound]

private def ranked (formulas : List Ty) (a : Ty) : Nat :=
  (formulaIndex formulas a).elim 0 (fun i => i.val + 1)

/-- One row per formula. Elimination columns follow the original formula
order and contain only the corresponding implication's ordinal. -/
def row (formulas : List Ty) (goal : Ty) : List Nat :=
  (match goal with
    | .atom _ => [0, 0]
    | .arr domain result => [ranked formulas domain, ranked formulas result]) ++
    formulas.map (fun domain => ranked formulas (.arr domain goal))

theorem row_length (formulas : List Ty) (goal : Ty) : (row formulas goal).length = formulas.length + 2 := by
  cases goal <;> simp [row]

theorem row_fit (formulas : List Ty) (goal : Ty) :
    ∀ x ∈ row formulas goal, x ≤ formulas.length := by
  have checked (a : Ty) : ranked formulas a ≤ formulas.length := by
    unfold ranked
    cases formulaIndex formulas a with
    | none => simp
    | some j => exact j.isLt
  intro x hx
  simp only [row, List.mem_append, List.mem_map] at hx
  rcases hx with h | ⟨domain, _, rfl⟩
  · cases goal with
    | atom n =>
      have zero : x = 0 := by simpa using h
      omega
    | arr a b =>
      simp at h
      rcases h with rfl | rfl
      · exact checked a
      · exact checked b
  · exact checked (.arr domain goal)

/-- The intro columns are independent of the world. Ordinal zero is absent,
while positive ordinals count from one. -/
def introColumns (formulas : List Ty) : Ty → Nat × Nat
  | .atom _ => (0, 0)
  | .arr a b => (ranked formulas a, ranked formulas b)

def expanded (m w d : Nat) : Nat :=
  if w.testBit (m - d) then w else w + 2 ^ (m - d)

private def introSlot (m w d c : Nat) : Nat :=
  if d = 0 ∨ c = 0 then 0 else expanded m w d * m + c

theorem old_intro_address (formulas : List Ty) (w : Nat) (goal : Ty)
    (unique : formulas.Nodup) (bound : w < 2 ^ formulas.length)
    (domains : ∀ a b, goal = .arr a b → a ∈ formulas) :
    let cols := introColumns formulas goal
    introSlot formulas.length w cols.1 cols.2 =
      D5.S0.Rewriting.P4AddressCode.introAddress formulas w goal := by
  cases goal with
  | atom => rfl
  | arr a b =>
    have present := domains a b rfl
    have domain : ranked formulas a = formulas.idxOf a + 1 := by
      simp [ranked, formulaIndex, present]
    cases found : formulaIndex formulas b with
    | none => simp [introColumns, introSlot, ranked, found,
        D5.S0.Rewriting.P4AddressCode.introAddress]
    | some i =>
      have codomain : ranked formulas b = i.val + 1 := by simp [ranked, found, Option.elim]
      simp only [introColumns, domain, codomain, introSlot, Nat.add_one_ne_zero, false_or, ite_false,
        expanded, D5.S0.Rewriting.P4AddressCode.introAddress, found]
      rw [show formulas.length - (formulas.idxOf a + 1) =
        formulas.length - 1 - formulas.idxOf a by omega, ← insert_world _ _ _ unique bound present]
      omega

private def widen : Scalar := sub (comp fst fst) snd
private def previousWorld : Scalar := comp snd fst
private def included : Scalar := comp getBit (pair previousWorld widen)
private def setWord : Scalar := add previousWorld (comp powerOfTwo widen)
private def grow : Scalar := choose included setWord previousWorld

/-- A single fixed object enlarges any original world from its rank and the
one-based assumption ordinal. -/
def expandWorld : Code := Scalar.code grow

theorem expand_world (m w d : Nat) :
    expandWorld.eval (Nat.pair (Nat.pair m w) d) = Part.some (expanded m w d) := by
  rw [expandWorld, Scalar.correct]
  simp only [grow, choose, included, comp, pair, bit_value, widen, previousWorld, sub_value, fst, snd,
    Nat.unpair_pair, expanded, setWord, add_value, power_value]
  cases w.testBit (m-d) <;> rfl

#print axioms insert_world
#print axioms old_intro_address
#print axioms expand_world

private def introLength : Scalar := comp fst fst
private def introColumn : Scalar := comp fst snd
private def resultColumn : Scalar := comp snd snd
private def grown : Scalar := comp grow (pair fst introColumn)
private def indexValue : Scalar :=
  add (comp multiply (pair grown introLength)) resultColumn
private def actualIntro : Scalar :=
  choose introColumn (lit 0) (choose resultColumn (lit 0) indexValue)

def introTarget : Code := Scalar.code actualIntro

theorem intro_target (m w d c : Nat) :
    introTarget.eval (Nat.pair (Nat.pair m w) (Nat.pair d c)) =
      Part.some (introSlot m w d c) := by
  rw [introTarget, Scalar.correct]
  have expandedWorld : Scalar.value grown (Nat.pair (Nat.pair m w) (Nat.pair d c)) =
      expanded m w d := by
    simpa only [grown, comp, pair, fst, snd, introColumn, Nat.unpair_pair] using
      Part.some_inj.mp ((Scalar.correct grow _).symm.trans (expand_world m w d))
  simp only [actualIntro, choose, introColumn, resultColumn, comp, fst, snd, Nat.unpair_pair,
    lit, introSlot]
  by_cases hd : d = 0
  · simp [hd]
  · by_cases hc : c = 0
    · simp [hc]
    · simp only [hd, hc, false_or, ite_false, indexValue, add_value, comp, pair, multiply,
        introLength, resultColumn, fst, snd, Nat.unpair_pair, expandedWorld]

theorem source_intro (formulas : List Ty) (w : Nat) (goal : Ty)
    (unique : formulas.Nodup) (bound : w < 2 ^ formulas.length)
    (domains : ∀ a b, goal = .arr a b → a ∈ formulas) :
    let cols := introColumns formulas goal
    introTarget.eval (Nat.pair (Nat.pair formulas.length w) (Nat.pair cols.1 cols.2)) =
      Part.some (D5.S0.Rewriting.P4AddressCode.introAddress formulas w goal) :=
  (intro_target _ _ _ _).trans (congrArg Part.some (old_intro_address _ _ _ unique bound domains))

private def choiceFromColumn (m w ordinal arrow : Nat) : Choice :=
  if arrow = 0 then Choice.mk 0 0 0
  else Choice.mk (ordinal + 3) (w * m + (arrow - 1)) (w * m + ordinal)

theorem source_elimination (formulas : List Ty) (w : Nat) (goal domain : Ty)
    (present : domain ∈ formulas) :
    choiceFromColumn formulas.length w (formulas.idxOf domain)
      (ranked formulas (.arr domain goal)) = choiceRow formulas w goal domain := by
  have actual : formulaIndex formulas domain =
      some ⟨formulas.idxOf domain, List.idxOf_lt_length_iff.mpr present⟩ := by
    simp [formulaIndex, present]
  cases arrow : formulaIndex formulas (.arr domain goal) with
  | none => simp [choiceFromColumn, ranked, choiceRow, arrow]
  | some i => simp [choiceFromColumn, ranked, choiceRow, arrow, actual]

#print axioms source_intro
#print axioms source_elimination

end D5.S0.Rewriting.P4FactoredRules
