import NegativeConeCode

set_option autoImplicit false
namespace D5.S0.Rewriting.P4NegativeRowsCode

open Nat.Partrec (Code)
open P4NegativeConeCode (pack push pushCode push_value packed_length subset subset_value)
open private Scalar Scalar.code Scalar.value Scalar.correct
  arg lit fst snd comp pair repeatStep pred dispatch dispatch_value
  add add_value from D5.S0.Rewriting.TypedSKRunCode
open private getBit bit_value multiply from BitmapRoundCode
open TypedSK (Ty)

def listHead : Scalar := comp fst snd
def listTail : Scalar := pair (comp pred fst) (comp snd snd)

theorem head_value (x : Nat) (xs : List Nat) :
    Scalar.value listHead (pack (x :: xs)) = x := by
  simp [listHead, pack, push, comp, fst, snd]

theorem tail_value (x : Nat) (xs : List Nat) :
    Scalar.value listTail (pack (x :: xs)) = pack xs := by
  simp [listTail, pack, push, comp, pair, fst, snd, pred]

-- The accumulator is (fixed environment, (remaining list, output list)).
private def remaining : Scalar := comp fst snd
private def output : Scalar := comp snd snd
private def currentArgs : Scalar :=
  pair fst (pair (comp listHead remaining)
    (pair (comp pred (comp fst remaining)) output))

private def visit (step : Scalar) : Scalar :=
  pair fst (pair (comp listTail remaining) (comp step currentArgs))

/-- Visit exactly the stored length. In a reversed list, the remaining
tail's length is the current value's original dense index. -/
def collect (step : Scalar) : Scalar := comp output
  (comp (repeatStep (visit step)) (pair arg (comp fst remaining)))

def ordered (f : Nat → Nat → List Nat) : List Nat → List Nat
  | [] => []
  | x :: xs => ordered f xs ++ f x xs.length

private theorem visits (step : Scalar) (env : Nat) (f : Nat → Nat → List Nat)
    (xs acc : List Nat)
    (one : ∀ x ∈ xs, ∀ i tail, Scalar.value step
      (Nat.pair env (Nat.pair x (Nat.pair i (pack tail)))) = pack (f x i ++ tail)) :
    ((Scalar.value (visit step))^[xs.length]) (Nat.pair env (Nat.pair (pack xs) (pack acc))) =
      Nat.pair env (Nat.pair 0 (pack (ordered f xs ++ acc))) := by
  induction xs generalizing acc with
  | nil => simp [pack, ordered]
  | cons x xs ih =>
    rw [List.length_cons, Function.iterate_succ_apply]
    have single : Scalar.value (visit step) (Nat.pair env (Nat.pair (pack (x :: xs)) (pack acc))) =
        Nat.pair env (Nat.pair (pack xs) (pack (f x xs.length ++ acc))) := by
      simp only [visit, currentArgs, comp, pair, fst, snd, remaining, output, Nat.unpair_pair,
        head_value, tail_value, packed_length, List.length_cons, pred]
      change (Nat.pair env (Nat.pair (pack xs) (Scalar.value step
        (Nat.pair env (Nat.pair x (Nat.pair xs.length (pack acc))))))) = _
      rw [one x List.mem_cons_self]
    rw [single, ih _ (fun v hv => one v (List.mem_cons_of_mem _ hv))]
    simp only [ordered, List.append_assoc]

theorem collect_value (step : Scalar) (env : Nat) (f : Nat → Nat → List Nat)
    (xs acc : List Nat)
    (one : ∀ x ∈ xs, ∀ i tail, Scalar.value step
      (Nat.pair env (Nat.pair x (Nat.pair i (pack tail)))) = pack (f x i ++ tail)) :
    Scalar.value (collect step) (Nat.pair env (Nat.pair (pack xs) (pack acc))) =
      pack (ordered f xs ++ acc) := by
  simp only [collect, comp, repeatStep, pair, Nat.unpair_pair, arg, id_eq,
    remaining, fst, snd, packed_length, visits _ _ _ xs acc one, output]

theorem ordered_fin (xs : List Nat) (f : Nat → Nat → List Nat) :
    ordered f xs =
      (List.finRange xs.reverse.length).flatMap (fun i => f (xs.reverse.get i) i.val) := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    rw [ordered, ih]
    have extend (ys : List Nat) (v : Nat) :
        (List.finRange (ys ++ [v]).length).flatMap (fun i => f ((ys ++ [v]).get i) i.val) =
          (List.finRange ys.length).flatMap (fun i => f (ys.get i) i.val) ++ f v ys.length := by
      have align {a b : Nat} (h : a = b) (g : Fin b → List Nat) :
          (List.finRange b).flatMap g = (List.finRange a).flatMap (fun i => g (i.cast h)) := by
        subst b
        rfl
      have same : ys.length + 1 = (ys ++ [v]).length := by simp
      rw [align same, List.finRange_succ_last, List.flatMap_append, List.flatMap_map, List.flatMap_singleton]
      congr 1
      · apply List.flatMap_congr
        intro i _
        simp [List.get_eq_getElem, List.getElem_append_left, i.isLt]
      · simp [List.get_eq_getElem, List.getElem_append_right]
    have asAppend : (x :: xs).reverse = xs.reverse ++ [x] := List.reverse_cons
    rw [show (List.finRange (x :: xs).reverse.length).flatMap (fun i => f ((x :: xs).reverse.get i) i.val) =
      (List.finRange (xs.reverse ++ [x]).length).flatMap (fun i => f ((xs.reverse ++ [x]).get i) i.val) from
        congrArg (fun ys : List Nat => (List.finRange ys.length).flatMap (fun i => f (ys.get i) i.val)) asAppend]
    simpa only [List.length_reverse] using (extend xs.reverse x).symm

-- An edge visit gets target absolute world and dense index from the inner cursor.
-- Its environment is (width, (source absolute world, source dense index)).
private def edgeTest : Scalar := comp subset
  (pair (pair (comp fst (comp snd fst)) (comp fst snd)) (comp fst fst))
private def edgeValue : Scalar := pair (comp snd (comp snd fst)) (comp fst (comp snd snd))
private def kept : Scalar := comp snd (comp snd snd)
private def visitEdge : Scalar := dispatch edgeTest kept (comp pushCode (pair edgeValue kept))

def oneEdge (source i target j : Nat) : List Nat :=
  if P4ConeModel.maskLe source target then [Nat.pair i j] else []

private theorem edge_value (m source i target j : Nat) (hs : source < 2 ^ m) (acc : List Nat) :
    Scalar.value visitEdge
      (Nat.pair (Nat.pair m (Nat.pair source i)) (Nat.pair target (Nat.pair j (pack acc)))) =
      pack (oneEdge source i target j ++ acc) := by
  simp only [visitEdge, dispatch_value, edgeTest, edgeValue, kept, comp, pair, fst, snd,
    Nat.unpair_pair, subset_value _ _ _ hs, push_value, oneEdge]
  cases P4ConeModel.maskLe source target <;> simp [pack]

-- A source visit carries (width, all worlds) as its fixed environment.
private def visitEdgeRow : Scalar := comp (collect visitEdge)
  (pair (pair (comp fst fst) (pair (comp fst snd) (comp fst (comp snd snd))))
    (pair (comp snd fst) kept))

def edges (worldsRev : List Nat) : List Nat :=
  ordered (fun w i => ordered (oneEdge w i) worldsRev) worldsRev

def edgeRows : Scalar := comp (collect visitEdgeRow)
  (pair arg (pair snd (lit 0)))

theorem edges_value (m : Nat) (xs : List Nat) (bounded : ∀ w ∈ xs, w < 2 ^ m) :
    Scalar.value edgeRows (Nat.pair m (pack xs)) = pack (edges xs) := by
  unfold edgeRows
  simp only [comp, pair, arg, id_eq, snd, lit, Nat.unpair_pair, ← pack.eq_1]
  rw [collect_value _ _ (fun w i => ordered (oneEdge w i) xs)]
  · simp [edges]
  · intro w hw i tail
    simp only [visitEdgeRow, comp, pair, fst, snd, kept, Nat.unpair_pair]
    exact collect_value _ _ (oneEdge w i) xs tail
      (fun target _ j acc => edge_value m w i target j (bounded w hw) acc)

-- The numerical original formula table uses its own list prefix. Reverse
-- it once into the same length-bearing stack as the cone worlds.
private def flipTableStep : Scalar :=
  pair (comp snd (comp snd fst)) (comp pushCode (pair (comp fst (comp snd fst)) snd))

private def flipTable : Scalar := comp snd
  (comp (repeatStep flipTableStep) (pair (pair snd (lit 0)) fst))

private theorem flip_loop (xs : List Ty) (acc : List Nat) :
    ((Scalar.value flipTableStep)^[xs.length]) (Nat.pair (TypeFieldSequence.pack xs) (pack acc)) =
      Nat.pair 0 (pack ((xs.reverse.map TypeFieldAST.ast) ++ acc)) := by
  induction xs generalizing acc with
  | nil => rfl
  | cons x xs ih =>
    rw [List.length_cons, Function.iterate_succ_apply]
    simp only [flipTableStep, TypeFieldSequence.pack]
    change ((Scalar.value flipTableStep)^[xs.length])
      (Scalar.value flipTableStep
        (Nat.pair (Nat.pair 1 (Nat.pair (TypeFieldAST.ast x) (TypeFieldSequence.pack xs))) (pack acc))) = _
    have stepExact : Scalar.value flipTableStep (Nat.pair (Nat.pair 1 (Nat.pair (TypeFieldAST.ast x) (TypeFieldSequence.pack xs))) (pack acc)) = Nat.pair (TypeFieldSequence.pack xs) (pack (TypeFieldAST.ast x :: acc)) := by
      simp only [flipTableStep, comp, pair, fst, snd, Nat.unpair_pair, push_value, pack.eq_2]
    rw [stepExact]
    rw [ih]
    simp

theorem flip_value (u : List Ty) :
    Scalar.value flipTable (Nat.pair u.length (TypeFieldSequence.pack u)) =
      pack (u.reverse.map TypeFieldAST.ast) := by
  simp only [flipTable, comp, snd, repeatStep, pair, fst, lit, Nat.unpair_pair, ← pack.eq_1,
    flip_loop, List.append_nil]

-- Inner atom visit gets (formula width,(old bits,(absolute world,dense id))).
private def formulaId : Scalar := comp fst snd
private def atomAddress : Scalar :=
  let world := comp fst (comp snd (comp snd fst))
  let width := comp fst fst
  let position := comp fst (comp snd snd)
  add (comp multiply (pair world width)) position

private def markedBit : Scalar := comp getBit (pair (comp fst (comp snd fst)) atomAddress)
private def atomValue : Scalar :=
  pair (comp snd (comp snd (comp snd fst))) (comp snd formulaId)
private def visitAtom : Scalar :=
  dispatch (comp fst formulaId)
    (dispatch markedBit kept (comp pushCode (pair atomValue kept))) kept

def oneAtom (m bits w i ast k : Nat) : List Nat :=
  if ast.unpair.1 = 0 ∧ bits.testBit (w * m + k) then [Nat.pair i ast.unpair.2] else []

private theorem atom_value (m bits w i ast k : Nat) (acc : List Nat) :
    Scalar.value visitAtom
      (Nat.pair (Nat.pair m (Nat.pair bits (Nat.pair w i))) (Nat.pair ast (Nat.pair k (pack acc)))) =
      pack (oneAtom m bits w i ast k ++ acc) := by
  simp only [visitAtom, dispatch_value, formulaId, markedBit, atomAddress, atomValue, kept, comp,
    pair, fst, snd, Nat.unpair_pair, add_value, multiply, bit_value, push_value, oneAtom]
  by_cases tag : ast.unpair.1 = 0 <;> cases bit : bits.testBit (w*m+k) <;> simp [tag, pack]

-- Outer atom visit carries ((width,old bits),all reversed formula ASTs).
private def visitAtomRow : Scalar := comp (collect visitAtom)
  (pair (pair (comp fst (comp fst fst)) (pair (comp snd (comp fst fst))
    (pair (comp fst snd) (comp fst (comp snd snd))))) (pair (comp snd fst) kept))

def atoms (m bits : Nat) (formulaRev worldsRev : List Nat) : List Nat :=
  ordered (fun w i => ordered (fun ast k => oneAtom m bits w i ast k) formulaRev) worldsRev

def atomRows : Scalar := comp (collect visitAtomRow)
  (pair fst (pair snd (lit 0)))

theorem atoms_value (m bits : Nat) (astRev wsRev : List Nat) :
    Scalar.value atomRows (Nat.pair (Nat.pair (Nat.pair m bits) (pack astRev)) (pack wsRev)) =
      pack (atoms m bits astRev wsRev) := by
  unfold atomRows
  simp only [comp, pair, fst, snd, lit, Nat.unpair_pair, ← pack.eq_1]
  rw [collect_value _ _ (fun w i => ordered (fun ast k => oneAtom m bits w i ast k) astRev)]
  · simp [atoms]
  · intro w _ i tail
    simp only [visitAtomRow, comp, pair, fst, snd, kept, Nat.unpair_pair]
    exact collect_value _ _ _ astRev tail (fun ast _ k acc => atom_value m bits w i ast k acc)

def reverseFormulaTable : Scalar := flipTable

#print axioms ordered_fin
#print axioms edges_value
#print axioms flip_value
#print axioms atoms_value
end D5.S0.Rewriting.P4NegativeRowsCode
