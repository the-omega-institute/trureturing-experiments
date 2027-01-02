import NegativeCanonicalWire

set_option autoImplicit false
namespace D5.S0.Rewriting.P4StreamRows

open TypedSK (Ty)
open Nat.Partrec (Code)
open P4NegativeConeCode (pack pushCode push_value packed_length conePlan cone_plan_value
  subset subset_value)
open P4NegativeRowsCode (listHead listTail head_value tail_value)
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit fst snd comp pair repeatStep
  inc add add_value dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private getBit bit_value multiply from BitmapRoundCode

-- Cursor = ((environment, current ordinal), (remaining ordered items, accumulator)).
private def wEnv : Scalar := comp fst fst
private def wIndex : Scalar := comp snd fst
private def todo : Scalar := comp fst snd
private def acc : Scalar := comp snd snd
private def callArgs : Scalar :=
  pair wEnv (pair (comp listHead todo) (pair wIndex acc))

private def step (effect : Scalar) : Scalar :=
  pair (pair wEnv (comp inc wIndex)) (pair (comp listTail todo) (comp effect callArgs))

/-- Input is (environment,(ordered item stack,accumulator)). Only the input
stack is paired recursively. The accumulator is an arbitrary stream state. -/
def walk (effect : Scalar) : Scalar :=
  let boot := pair (pair fst (lit 0)) snd
  comp acc (comp (repeatStep (step effect)) (pair boot (comp fst todo)))

def visits {α : Type} (f : Nat → Nat → α → α) (i : Nat) (xs : List Nat) (a : α) : α :=
  match xs with
  | [] => a
  | x :: tail => visits f (i+1) tail (f x i a)

private theorem walk_repeat (effect : Scalar) (env i : Nat) (xs : List Nat) (a : Nat)
    (f : Nat → Nat → Nat → Nat)
    (one : ∀ x ∈ xs, ∀ j z, Scalar.value effect
      (Nat.pair env (Nat.pair x (Nat.pair j z))) = f x j z) :
    ((Scalar.value (step effect))^[xs.length])
      (Nat.pair (Nat.pair env i) (Nat.pair (pack xs) a)) =
      Nat.pair (Nat.pair env (i + xs.length)) (Nat.pair 0 (visits f i xs a)) := by
  induction xs generalizing i a with
  | nil => simp [pack, visits]
  | cons x xs ih =>
    rw [List.length_cons, Function.iterate_succ_apply]
    have each : Scalar.value (step effect)
        (Nat.pair (Nat.pair env i) (Nat.pair (pack (x :: xs)) a)) =
        Nat.pair (Nat.pair env (i + 1)) (Nat.pair (pack xs) (f x i a)) := by
      simp only [step, wEnv, wIndex, todo, acc, callArgs, comp, pair, inc, fst, snd, Nat.unpair_pair,
        head_value, tail_value, one x List.mem_cons_self]
    rw [each, ih _ _ (fun v hv => one v (List.mem_cons_of_mem _ hv)), visits]
    have slots : i + 1 + xs.length = i + (xs.length + 1) := by omega
    rw [slots]

theorem walk_value (effect : Scalar) (env : Nat) (xs : List Nat) (a : Nat)
    (f : Nat → Nat → Nat → Nat)
    (one : ∀ x ∈ xs, ∀ j z, Scalar.value effect
      (Nat.pair env (Nat.pair x (Nat.pair j z))) = f x j z) :
    Scalar.value (walk effect) (Nat.pair env (Nat.pair (pack xs) a)) = visits f 0 xs a := by
  simp only [walk, comp, pair, acc, todo, repeatStep, lit, fst, snd, Nat.unpair_pair,
    packed_length, walk_repeat effect env 0 xs a f one]

private def reverseStep : Scalar := comp pushCode (pair (comp fst snd) (comp snd (comp snd snd)))
def reverseStack : Scalar := comp (walk reverseStep) (pair (lit 0) (pair arg (lit 0)))

private theorem push_reverse (xs acc : List Nat) (i : Nat) :
    visits (fun x _ out => P4NegativeConeCode.push x out) i xs (pack acc) =
      pack (xs.reverse ++ acc) := by
  induction xs generalizing i acc with
  | nil => rfl
  | cons x xs ih =>
    change visits _ _ _ (pack (x :: acc)) = _
    rw [ih]
    simp

theorem reverse_value (xs : List Nat) :
    Scalar.value reverseStack (pack xs) = pack xs.reverse := by
  simp only [reverseStack, comp, pair, lit, arg, id_eq]
  change Scalar.value (walk reverseStep) (Nat.pair 0 (Nat.pair (pack xs) (pack []))) = _
  rw [walk_value _ _ _ _ (fun x _ out => P4NegativeConeCode.push x out)]
  · have done := push_reverse xs [] 0
    simp only [List.append_nil] at done
    exact done
  · intro x _ j z
    simp only [reverseStep, comp, pair, fst, snd, Nat.unpair_pair, push_value]

-- Inner edge: environment (m,(source absolute,source dense)).
private def edgeGuard : Scalar := comp subset
  (pair (pair (comp fst (comp snd fst)) (comp fst snd)) (comp fst fst))
private def edgePair : Scalar := pair (comp snd (comp snd fst)) (comp fst (comp snd snd))
private def previous : Scalar := comp snd (comp snd snd)
private def edgeEffect (emit : Scalar) : Scalar :=
  dispatch edgeGuard previous (comp emit (pair edgePair previous))

-- Outer edge: environment (m, all ascending world masks).
private def edgeRow (emit : Scalar) : Scalar :=
  comp (walk (edgeEffect emit))
    (pair (pair (comp fst fst) (pair (comp fst snd) (comp fst (comp snd snd))))
      (pair (comp snd fst) previous))

/-- (width,(world plan,initial stream state)). -/
def streamEdges (emit : Scalar) : Scalar :=
  comp (walk (edgeRow emit)) (pair (pair fst (comp fst snd)) snd)

def edgeStream {α : Type} (emit : Nat → Nat → α → α) (worlds : List Nat) (initial : α) : α :=
  visits (fun w i z =>
    visits (fun v j old => if P4ConeModel.maskLe w v then emit i j old else old) 0 worlds z)
    0 worlds initial

theorem edge_stream (emit : Scalar) (f : Nat → Nat → Nat → Nat)
    (m : Nat) (ws : List Nat) (all : ∀ w ∈ ws, w < 2^m) (initial : Nat)
    (out : ∀ i j acc, Scalar.value emit (Nat.pair (Nat.pair i j) acc) = f i j acc) :
    Scalar.value (streamEdges emit) (Nat.pair m (Nat.pair (pack ws) initial)) =
      edgeStream f ws initial := by
  simp only [streamEdges, comp, pair, fst, snd, Nat.unpair_pair, edgeStream]
  apply walk_value
  intro w hw i z
  simp only [edgeRow, comp, pair, fst, snd, Nat.unpair_pair, previous]
  apply walk_value
  intro v _ j acc
  simp only [edgeEffect, dispatch_value, edgeGuard, edgePair, previous, comp, pair,
    fst, snd, Nat.unpair_pair, subset_value _ _ _ (all w hw), out]
  cases P4ConeModel.maskLe w v <;> rfl

-- Inner atom: environment (m,(old marks,(absolute world,dense world))).
private def markAddress : Scalar :=
  let world := comp fst (comp snd (comp snd fst))
  let width := comp fst fst
  let ordinal := comp fst (comp snd snd)
  add (comp multiply (pair world width)) ordinal

private def atomGuard : Scalar := comp getBit (pair (comp fst (comp snd fst)) markAddress)
private def atomId : Scalar := comp fst snd
private def atomPair : Scalar := pair (comp snd (comp snd (comp snd fst))) (comp snd atomId)

private def atomEffect (emit : Scalar) : Scalar :=
  dispatch (comp fst atomId)
    (dispatch atomGuard previous (comp emit (pair atomPair previous))) previous

-- Outer atom: environment ((m,old marks),ascending original AST table).
private def atomRow (emit : Scalar) : Scalar :=
  comp (walk (atomEffect emit))
    (pair (pair (comp fst (comp fst fst)) (pair (comp snd (comp fst fst))
      (pair (comp fst snd) (comp fst (comp snd snd)))))
      (pair (comp snd fst) previous))

/-- (((width,marks),formula plan),(world plan,initial stream state)). -/
def streamAtoms (emit : Scalar) : Scalar := comp (walk (atomRow emit)) arg

def atomStream {α : Type} (emit : Nat → Nat → α → α)
    (m bitmap : Nat) (asts ws : List Nat) (initial : α) : α :=
  visits (fun w i z => visits (fun typ k old =>
    if typ.unpair.1 = 0 ∧ bitmap.testBit (w*m+k)
    then emit i typ.unpair.2 old else old) 0 asts z) 0 ws initial

theorem atom_stream (emit : Scalar) (f : Nat → Nat → Nat → Nat)
    (m bitmap : Nat) (asts ws : List Nat) (initial : Nat)
    (out : ∀ i j acc, Scalar.value emit (Nat.pair (Nat.pair i j) acc) = f i j acc) :
    Scalar.value (streamAtoms emit)
      (Nat.pair (Nat.pair (Nat.pair m bitmap) (pack asts)) (Nat.pair (pack ws) initial)) =
      atomStream f m bitmap asts ws initial := by
  simp only [streamAtoms, comp, arg, id_eq, atomStream]
  apply walk_value
  intro w _ i z
  simp only [atomRow, comp, pair, fst, snd, Nat.unpair_pair, previous]
  apply walk_value
  intro typ _ k acc
  simp only [atomEffect, dispatch_value, atomGuard, atomPair, atomId, previous, comp, pair, fst, snd,
    Nat.unpair_pair, markAddress, multiply, add_value, bit_value, out]
  by_cases tag : typ.unpair.1 = 0 <;> cases flag : bitmap.testBit (w*m+k) <;> simp [tag]

#print axioms walk_value
#print axioms reverse_value
#print axioms edge_stream
#print axioms atom_stream
end D5.S0.Rewriting.P4StreamRows
