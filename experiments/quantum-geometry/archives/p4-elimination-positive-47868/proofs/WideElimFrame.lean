import RawFrameExact
import SharedElimIndex

set_option autoImplicit false
namespace D5.S0.Rewriting.P4WideElimFrame

open Nat.Partrec (Code)
open TypedSKCodec (Bits)
open TypedSKValueCodec (bitCode)
open TypedSKGoalCodec (field encode)
open TypedSK (Ty)
open P4Radix.ImportWord (word limit convert convert_value)
open P4WideDigits (readAt read_at)
open Lax51Proofs.RamToTM (bitsValue)
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit inc fst snd comp pair
  add add_value comp_eval pair_eval left_eval from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value equalFlag equalFlag_value from PairBoundaryCode
open private literal literal_value from StreamJoin
open private powerAt power_at from GoalFieldGuarded
open private branch from AtomSingleTest
open private bitsAt field_cat from RawFrameExact
open private bits_snoc from NegativeWireBuffer
open private bit_eq from WideDigits
open private push from GoalFrameSequenceFast

private theorem branch_value (test onZero onPositive : Scalar) (n : Nat) :
    Scalar.value (branch test onZero onPositive) n =
      if Scalar.value test n = 0 then Scalar.value onZero n else Scalar.value onPositive n := rfl

-- Stream register = (phase, ((payload length, payload number), closed stack)).
private def phase : Scalar := comp fst snd
private def buffer : Scalar := comp fst (comp snd snd)
private def closed : Scalar := comp snd (comp snd snd)
private def length : Scalar := comp fst buffer
private def closedNext : Scalar := comp inc (pair buffer closed)
private def needsPayload : Scalar := pair (lit 2) (comp snd snd)
private def close : Scalar := pair (lit 1) (pair (lit 0) closedNext)
private def delimiter : Scalar := branch fst close needsPayload

private def writeField : Scalar :=
  let count := comp fst snd
  let prior := comp snd snd
  pair (comp inc count) (branch fst prior (add (comp (powerAt 5 0) count) prior))

private def append : Scalar := pair (lit 1) (pair (comp writeField (pair fst buffer)) closed)
private def payload : Scalar :=
  branch (comp lessFlag (pair length (lit 20))) (lit 0) append
private def action : Scalar := branch phase (lit 0)
  (branch (comp equalFlag (pair phase (lit 1))) payload delimiter)

-- Use the same original declared width with a larger balanced digit block.
private def numeralBit (i : Nat) : Scalar :=
  if i < 128 then comp (readAt 7 i) (comp snd fst) else lit 0

private def visit (i : Nat) : Scalar :=
  let inside := comp lessFlag (pair (lit i) (comp fst fst))
  let checkPadding := branch (numeralBit i) snd (lit 0)
  pair fst (branch inside checkPadding (comp action (pair (numeralBit i) snd)))

private def scan (i : Nat) : Nat → Scalar
  | 0 => arg
  | n+1 => comp (scan (i+1) n) (visit i)

private def finish : Scalar :=
  branch (comp equalFlag (pair (comp phase arg) (lit 1))) (lit 0)
    (branch length closed (lit 0))

private def boot : Scalar :=
  pair (pair fst (comp (convert 7) snd)) (lit (Nat.pair 1 0))

private def checked : Scalar :=
  branch (comp lessFlag (pair fst (lit 130))) (lit 0)
    (branch (comp lessFlag (pair snd (literal 8 (2^128)))) (lit 0)
      (comp finish (comp (scan 0 129) boot)))

def frameReader : Code := Scalar.code checked
def typeReader : Code := .comp TypeFieldSequenceShell.fields (.pair frameReader .left)
def indexRule : Code := P4SharedElimIndex.withReader typeReader

private def state (p : Nat) (bs : Bits) (accepted : Nat) : Nat :=
  Nat.pair p (Nat.pair (bitCode bs) accepted)

private def env (bs : Bits) : Nat := Nat.pair bs.length (word 7 (bitsValue bs))
private theorem numeral_bit (bs : Bits) (i initial : Nat) (someBits : bitsValue bs < limit 7) :
    Scalar.value (numeralBit i) (Nat.pair (env bs) initial) = (bs.getD i false).toNat := by
  by_cases h : i < 128
  · have atWidth : i < 2^7 := h
    simp only [numeralBit, h, ite_true, comp, snd, fst, env, word, Nat.unpair_pair,
      read_at 7 _ _ atWidth, bit_eq, bitsAt]
  · have below : bitsValue bs < 2^i :=
      someBits.trans_le (Nat.pow_le_pow_right (by decide) (Nat.le_of_not_gt h))
    rw [← bitsAt]
    simp [numeralBit, h, lit, Nat.testBit_lt_two_pow below]

private theorem visit_inside (bs : Bits) (i initial : Nat) (spot : i < bs.length)
    (someBits : bitsValue bs < limit 7) :
    Scalar.value (visit i) (Nat.pair (env bs) initial) =
      Nat.pair (env bs) (Scalar.value action (Nat.pair (bs.getD i false).toNat initial)) := by
  simp only [visit, comp, pair, fst, snd, env, lit, Nat.unpair_pair, lessFlag_value, spot, ite_true,
    branch_value, Nat.one_ne_zero, ite_false]
  rw [show Nat.pair bs.length (word 7 (bitsValue bs)) = env bs from rfl, numeral_bit _ _ _ someBits]

private theorem visit_outside (bs : Bits) (i initial : Nat) (spot : bs.length ≤ i)
    (someBits : bitsValue bs < limit 7) :
    Scalar.value (visit i) (Nat.pair (env bs) initial) = Nat.pair (env bs) initial := by
  have out : ¬ i < bs.length := Nat.not_lt.mpr spot
  have empty : bs.getD i false = false := by simp [List.getD, List.getElem?_eq_none spot]
  simp only [visit, comp, pair, fst, snd, env, lit, Nat.unpair_pair, lessFlag_value, out, ite_false,
    branch_value, ite_true]
  rw [show Nat.pair bs.length (word 7 (bitsValue bs)) = env bs from rfl, numeral_bit _ _ _ someBits, empty]
  rfl

private def execute (initial : Nat) (bs : Bits) : Nat :=
  bs.foldl (fun acc b => Scalar.value action (Nat.pair b.toNat acc)) initial

private theorem scan_segment (before chunk after : Bits) (initial : Nat)
    (someBits : bitsValue (before ++ chunk ++ after) < limit 7) :
    Scalar.value (scan before.length chunk.length) (Nat.pair (env (before ++ chunk ++ after)) initial) =
      Nat.pair (env (before ++ chunk ++ after)) (execute initial chunk) := by
  induction chunk generalizing before initial with
  | nil => rfl
  | cons b chunk ih =>
    have loc : before.length < (before ++ (b :: chunk) ++ after).length := by simp
    have head : (before ++ (b :: chunk) ++ after).getD before.length false = b := by
      rw [List.append_assoc]
      unfold List.getD
      rw [List.getElem?_append_right (Nat.le_refl before.length), Nat.sub_self]
      simp
    simp only [List.length_cons, scan, comp, visit_inside _ _ _ loc someBits, head, execute, List.foldl_cons]
    have same : (before ++ [b]) ++ chunk ++ after = before ++ (b::chunk) ++ after := by simp
    have hyp := ih (before ++ [b]) (Scalar.value action (Nat.pair b.toNat initial)) (by simpa only [same] using someBits)
    simpa only [same, List.length_append, List.length_singleton, execute] using hyp

private theorem scan_outside (bs : Bits) (start steps initial : Nat) (spot : bs.length ≤ start)
    (someBits : bitsValue bs < limit 7) :
    Scalar.value (scan start steps) (Nat.pair (env bs) initial) = Nat.pair (env bs) initial := by
  induction steps generalizing start with
  | zero => rfl
  | succ n ih =>
    simp only [scan, comp, visit_outside _ _ _ spot someBits]
    exact ih _ (by omega)

private theorem scan_append (i a b input : Nat) :
    Scalar.value (scan i (a+b)) input =
      Scalar.value (scan (i+a) b) (Scalar.value (scan i a) input) := by
  induction a generalizing i input with
  | zero => simp [scan, arg]
  | succ a ih =>
    have sum : a+1+b = a+b+1 := by omega
    simp only [sum, scan, comp, ih, show i+1+a = i+(a+1) by omega]

private theorem accepts_next (prior : Bits) (stack : Nat) :
    Scalar.value action (Nat.pair 1 (state 1 prior stack)) = state 2 prior stack := by
  simp [action, phase, delimiter, needsPayload, branch_value, equalFlag_value, state,
    fst, snd, comp, pair, lit]

private theorem accepts_digit (prior : Bits) (stack : Nat) (b : Bool) (len : prior.length < 20) :
    Scalar.value action (Nat.pair b.toNat (state 2 prior stack)) = state 1 (prior ++ [b]) stack := by
  have bound : prior.length < 0 + 2^5 := by omega
  cases b <;>
    simp [action, phase, state, branch_value, buffer, writeField, payload, length, append, closed,
      equalFlag_value, lessFlag_value, comp, pair, fst, snd, lit, inc, bitCode, len, bits_snoc,
      power_at 5 0 _ (Nat.zero_le _) bound, add_value, Nat.add_comm]

private theorem accepts_stop (prior : Bits) (stack : Nat) :
    Scalar.value action (Nat.pair 0 (state 1 prior stack)) = state 1 [] (push stack prior) := by
  simp [action, phase, state, delimiter, close, branch_value, equalFlag_value, buffer,
    closedNext, closed, comp, pair, fst, snd, inc, lit, bitCode, bitsValue, push,
    List.length_nil, bitsValue, show Nat.pair 0 0 = 0 from rfl]
private theorem fold_field (remaining prior : Bits) (stack : Nat) (len : prior.length + remaining.length ≤ 20) :
    execute (state 1 prior stack) (field remaining []) =
      state 1 [] (push stack (prior ++ remaining)) := by
  induction remaining generalizing prior with
  | nil =>
    simp only [field, execute, List.foldl_cons, List.foldl_nil, List.append_nil, Bool.toNat_false]
    exact accepts_stop prior stack
  | cons b rest ih =>
    have head : prior.length < 20 := by simp at len; omega
    have tail : (prior ++ [b]).length + rest.length ≤ 20 := by simp at len ⊢; omega
    simp only [field, execute, List.foldl_cons, Bool.toNat_true]
    change (field rest []).foldl _ (Scalar.value action (Nat.pair b.toNat
      (Scalar.value action (Nat.pair 1 (state 1 prior stack))))) = _
    rw [accepts_next, accepts_digit _ _ _ head]
    exact (ih _ tail).trans (by simp)

def frames (payloads : List Bits) : Bits := payloads.foldr field []

private theorem fold_stack (payloads : List Bits) (initial : Nat) (fit : ∀ p ∈ payloads, p.length ≤ 20) :
    execute (state 1 [] initial) (frames payloads) =
      state 1 [] (payloads.foldl push initial) := by
  induction payloads generalizing initial with
  | nil => rfl
  | cons p ps ih =>
    change execute (state 1 [] initial) (field p (frames ps)) =
      state 1 [] (ps.foldl push (push initial p))
    rw [field_cat]
    simp only [execute, List.foldl_append]
    have first := fold_field p [] initial (by simpa using fit p List.mem_cons_self)
    simp only [List.nil_append, execute] at first
    rw [first]
    exact ih _ (fun x mem => fit x (List.mem_cons_of_mem _ mem))

private theorem finish_closed (bs : Bits) (stack : Nat) :
    Scalar.value finish (Nat.pair (env bs) (state 1 [] stack)) = stack := by
  simp only [finish, phase, buffer, closed, length, state, equalFlag_value, branch_value, arg, id_eq,
    comp, fst, snd, pair, lit, Nat.unpair_pair, show bitCode [] = 0 from rfl, show Nat.unpair 0 = (0,0) from rfl, ite_true, ite_false, Nat.one_ne_zero]

/-- On every admitted width and field capacity, the raw Code outputs the same
closed ordered field stack as the inherited reader. Leading empty cells and
the final delimiter position are retained through the declared length. -/
theorem exact (xs : List Bits) (width : (frames xs).length ≤ 129)
    (numeric : bitsValue (frames xs) < limit 7)
    (fit : ∀ p ∈ xs, p.length ≤ 20) :
    frameReader.eval (bitCode (frames xs)) =
      Part.some (GoalFrameSequenceFast.pack xs) := by
  let bs := frames xs
  have b : bs.length < 130 := by dsimp [bs]; omega
  have seed : Scalar.value boot (bitCode bs) = Nat.pair (env bs) (state 1 [] 0) := by
    simp only [boot, bitCode, env, state, comp, pair, fst, snd, lit, Nat.unpair_pair,
      List.length_nil, bitsValue, show Nat.pair 0 0 = 0 from rfl]
    rw [convert_value 7 (bitsValue bs) numeric]
  have good : bitsValue bs < 2^128 := numeric
  have runs := scan_segment [] bs [] (state 1 [] 0) (by simpa using numeric)
  simp only [List.nil_append, List.append_nil, List.length_nil] at runs
  have decomp : 129 = bs.length + (129-bs.length) := by dsimp [bs]; omega
  rw [frameReader, Scalar.correct]
  have checked_eq : Scalar.value checked (bitCode bs) =
      Scalar.value finish (Scalar.value (scan 0 129) (Scalar.value boot (bitCode bs))) := by
    simp only [checked, branch_value, comp, pair, fst, snd, lit, bitCode, Nat.unpair_pair, lessFlag_value,
      b, ite_true, Nat.one_ne_zero, ite_false, literal_value, good]
  rw [checked_eq, seed]
  have partition := scan_append 0 bs.length (129-bs.length) (Nat.pair (env bs) (state 1 [] 0))
  rw [← decomp, Nat.zero_add, runs] at partition
  rw [partition]
  rw [scan_outside _ _ _ _ (Nat.le_refl _) numeric]
  rw [fold_stack xs 0 fit, finish_closed]
  rfl

#print axioms exact
end D5.S0.Rewriting.P4WideElimFrame
