import RawFrames65

set_option autoImplicit false
namespace D5.S0.Rewriting.P4RawFrameExact

open Nat.Partrec (Code)
open TypedSKCodec (Bits)
open TypedSKValueCodec (bitCode)
open TypedSKGoalCodec (field)
open P4Radix.ImportWord (word bit limit convert_value)
open P4WideDigits (read_at)
open Lax51Proofs.RamToTM (bitsValue)
open private numeralBit visit action scan finish boot checked from RawFrames65
open private phase buffer closed length closedNext needsPayload close delimiter append payload from RawFrames65
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit inc fst snd comp pair
  dispatch_value comp_eval pair_eval left_eval from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag_value equalFlag_value from PairBoundaryCode
open private literal_value from StreamJoin
open private push from GoalFrameSequenceFast
open private bit_eq from WideDigits

private def state (p : Nat) (bs : Bits) (accepted : Nat) : Nat :=
  Nat.pair p (Nat.pair (P4StreamWindow.buffer 0 bs) accepted)

private theorem zeroBuffer : P4StreamWindow.buffer 0 [] = 0 := by
  simp [P4StreamWindow.buffer, bitsValue, Nat.pair]

private theorem bitsAt (bs : Bits) (i : Nat) : (bitsValue bs).testBit i = bs.getD i false := by
  induction bs generalizing i with
  | nil => simp [bitsValue]
  | cons b bs ih =>
    cases i with
    | zero => simp [bitsValue]
    | succ i => simp [bitsValue, Nat.testBit_bit_succ, ih]

private def env (bs : Bits) : Nat := Nat.pair bs.length (word 6 (bitsValue bs))

private theorem numeral_bit (bs : Bits) (i initial : Nat) (someBits : bitsValue bs < limit 6) :
    Scalar.value (numeralBit i) (Nat.pair (env bs) initial) = (bs.getD i false).toNat := by
  by_cases h : i < 64
  · have atWidth : i < 2^6 := h
    simp only [numeralBit, h, ite_true, comp, snd, fst, env, word, Nat.unpair_pair,
      read_at 6 _ _ atWidth, bit_eq, bitsAt]
  · have below : bitsValue bs < 2^i :=
      someBits.trans_le (Nat.pow_le_pow_right (by decide) (Nat.le_of_not_gt h))
    rw [← bitsAt]
    simp [numeralBit, h, lit, Nat.testBit_lt_two_pow below]

private theorem visit_inside (bs : Bits) (i initial : Nat) (spot : i < bs.length)
    (someBits : bitsValue bs < limit 6) :
    Scalar.value (visit i) (Nat.pair (env bs) initial) =
      Nat.pair (env bs) (Scalar.value action (Nat.pair (bs.getD i false).toNat initial)) := by
  simp only [visit, comp, pair, fst, snd, env, lit, Nat.unpair_pair, lessFlag_value, spot, ite_true,
    dispatch_value, Nat.one_ne_zero, ite_false]
  rw [show Nat.pair bs.length (word 6 (bitsValue bs)) = env bs from rfl, numeral_bit _ _ _ someBits]

private theorem visit_outside (bs : Bits) (i initial : Nat) (spot : bs.length ≤ i)
    (someBits : bitsValue bs < limit 6) :
    Scalar.value (visit i) (Nat.pair (env bs) initial) = Nat.pair (env bs) initial := by
  have out : ¬ i < bs.length := Nat.not_lt.mpr spot
  have empty : bs.getD i false = false := by simp [List.getD, List.getElem?_eq_none spot]
  simp only [visit, comp, pair, fst, snd, env, lit, Nat.unpair_pair, lessFlag_value, out, ite_false,
    dispatch_value, ite_true]
  rw [show Nat.pair bs.length (word 6 (bitsValue bs)) = env bs from rfl, numeral_bit _ _ _ someBits, empty]
  rfl

private def execute (initial : Nat) (bs : Bits) : Nat :=
  bs.foldl (fun acc b => Scalar.value action (Nat.pair b.toNat acc)) initial

private theorem scan_segment (before chunk after : Bits) (initial : Nat)
    (someBits : bitsValue (before ++ chunk ++ after) < limit 6) :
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
    (someBits : bitsValue bs < limit 6) :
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
  simp [action, phase, delimiter, needsPayload, dispatch_value, equalFlag_value, state,
    fst, snd, comp, pair, lit]

private theorem accepts_digit (prior : Bits) (stack : Nat) (b : Bool) (len : prior.length < 16) :
    Scalar.value action (Nat.pair b.toNat (state 2 prior stack)) = state 1 (prior ++ [b]) stack := by
  simp only [action, phase, state, comp, pair, fst, snd, Nat.unpair_pair, dispatch_value, Nat.reduceEqDiff,
    ite_false, ite_true, Nat.one_ne_zero, equalFlag_value, payload, length, buffer,
    P4StreamWindow.buffer, lessFlag_value, len, append, lit, closed]
  exact congrArg (fun n => Nat.pair 1 (Nat.pair n stack)) (P4StreamWindow.write_value 0 prior b)

private theorem accepts_stop (prior : Bits) (stack : Nat) (len : prior.length ≤ 16) :
    Scalar.value action (Nat.pair 0 (state 1 prior stack)) = state 1 [] (push stack prior) := by
  simp [action, state, phase, delimiter, close, dispatch_value, equalFlag_value, buffer,
    closedNext, closed, comp, pair, fst, snd, inc, lit, P4StreamWindow.buffer, P4StreamWindow.width,
    List.take_of_length_le len, bitCode, push, bitsValue, show Nat.pair 0 0 = 0 from rfl]
 
private theorem fold_field (remaining prior : Bits) (stack : Nat) (len : prior.length + remaining.length ≤ 16) :
    execute (state 1 prior stack) (field remaining []) =
      state 1 [] (push stack (prior ++ remaining)) := by
  induction remaining generalizing prior with
  | nil =>
    simp only [field, execute, List.foldl_cons, List.foldl_nil, List.append_nil, Bool.toNat_false]
    exact accepts_stop prior stack (by simpa using len)
  | cons b rest ih =>
    have head : prior.length < 16 := by simp at len; omega
    have tail : (prior ++ [b]).length + rest.length ≤ 16 := by simp at len ⊢; omega
    simp only [field, execute, List.foldl_cons, Bool.toNat_true]
    change (field rest []).foldl _ (Scalar.value action (Nat.pair b.toNat
      (Scalar.value action (Nat.pair 1 (state 1 prior stack))))) = _
    rw [accepts_next, accepts_digit _ _ _ head]
    exact (ih _ tail).trans (by simp)

private theorem field_cat (x tail : Bits) : field x tail = field x [] ++ tail := by
  induction x with
  | nil => rfl
  | cons b bs ih => simp [field, ih]

def frames (payloads : List Bits) : Bits := payloads.foldr field []

private theorem fold_stack (payloads : List Bits) (initial : Nat) (fit : ∀ p ∈ payloads, p.length ≤ 16) :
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
  simp only [finish, phase, buffer, closed, length, state, equalFlag_value, dispatch_value, arg, id_eq,
    comp, fst, snd, pair, lit, P4StreamWindow.buffer, Nat.unpair_pair, List.length_nil, ite_true, ite_false, Nat.one_ne_zero]

/-- On every admitted width and field capacity, the raw Code outputs the same
closed ordered field stack as the inherited reader. Leading empty cells and
the final delimiter position are retained through the declared length. -/
theorem exact (xs : List Bits) (width : (frames xs).length ≤ 65)
    (numeric : bitsValue (frames xs) < limit 6)
    (fit : ∀ p ∈ xs, p.length ≤ 16) :
    P4RawFrames65.frameReader.eval (bitCode (frames xs)) =
      Part.some (GoalFrameSequenceFast.pack xs) := by
  let bs := frames xs
  have b : bs.length < 66 := by dsimp [bs]; omega
  have seed : Scalar.value boot (bitCode bs) = Nat.pair (env bs) (state 1 [] 0) := by
    simp only [boot, bitCode, env, state, zeroBuffer, comp, pair, fst, snd, lit, Nat.unpair_pair,
      show Nat.pair 0 0 = 0 from rfl]
    rw [convert_value 6 (bitsValue bs) numeric]
  have good : bitsValue bs < 2^64 := numeric
  have runs := scan_segment [] bs [] (state 1 [] 0) (by simpa using numeric)
  simp only [List.nil_append, List.append_nil, List.length_nil] at runs
  have decomp : 65 = bs.length + (65-bs.length) := by dsimp [bs]; omega
  rw [P4RawFrames65.frameReader, Scalar.correct]
  have checked_eq : Scalar.value checked (bitCode bs) =
      Scalar.value finish (Scalar.value (scan 0 65) (Scalar.value boot (bitCode bs))) := by
    simp only [checked, dispatch_value, comp, pair, fst, snd, lit, bitCode, Nat.unpair_pair, lessFlag_value,
      b, ite_true, Nat.one_ne_zero, ite_false, literal_value, good]
  rw [checked_eq, seed]
  have partition := scan_append 0 bs.length (65-bs.length) (Nat.pair (env bs) (state 1 [] 0))
  rw [← decomp, Nat.zero_add, runs] at partition
  rw [partition]
  rw [scan_outside _ _ _ _ (Nat.le_refl _) numeric]
  rw [fold_stack xs 0 fit, finish_closed]
  rfl

#print axioms exact
end D5.S0.Rewriting.P4RawFrameExact
