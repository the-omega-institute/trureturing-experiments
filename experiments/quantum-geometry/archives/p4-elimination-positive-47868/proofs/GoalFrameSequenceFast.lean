import GoalFieldCodeFast
import GoalFrameSequenceCode
import PairPredecessor
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.GoalFrameSequenceFast

open Nat.Partrec (Code)
open TypedSKCodec (Bits encodeResult)
open TypedSKValueCodec (bitCode bitDecode bitDecode_exact)
open private field readField readField_exact rest_lt_field typeField contextFields
  from D5.S0.Rewriting.TypedSKGoalCodec
open private Scalar Scalar.mk Scalar.code Scalar.value Scalar.correct
  arg lit inc fst snd comp pair repeatStep pred dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode

private def push (stack : Nat) (payload : Bits) : Nat :=
  Nat.pair (bitCode payload) stack + 1

/-- Encode the raw payload sequence in source order. A positive register pops to
the last original field and the unchanged encoding of its preceding fields. -/
def pack (payloads : List Bits) : Nat := payloads.foldl push 0

@[simp] theorem pack_snoc (payloads : List Bits) (payload : Bits) :
    pack (payloads ++ [payload]) = push (pack payloads) payload := by
  simp [pack]

/-- A zero result rejects the request. On any positive result this exposes its
last raw payload and its remaining ordered sequence without re-parsing it. -/
def pop (encoded : Nat) : Option (Bits × Nat) :=
  if encoded = 0 then none else
    let p := (encoded - 1).unpair
    (bitDecode p.1).map fun payload => (payload, p.2)

theorem pop_snoc (payloads : List Bits) (payload : Bits) :
    pop (pack (payloads ++ [payload])) = some (payload, pack payloads) := by
  rw [pack_snoc]
  simp [pop, push, (bitDecode_exact _ _).mpr rfl]

/-- The exact raw field language. This layer preserves the type payload bits;
the subsequent type decoder checks the syntax and meaning of a type. -/
def frames (payloads : List Bits) : Bits := payloads.foldr field []

private def readFields : Nat → Bits → Option (List Bits)
  | _, [] => some []
  | 0, _ :: _ => none
  | fuel + 1, b :: bs => do
      let (payload, tail) ← readField (b :: bs)
      let rest ← readFields fuel tail
      return payload :: rest

private theorem readFields_exact (fuel : Nat) (bits : Bits) (payloads : List Bits)
    (enough : bits.length ≤ fuel) :
    readFields fuel bits = some payloads ↔ bits = frames payloads := by
  induction fuel generalizing bits payloads with
  | zero =>
    have empty : bits = [] := List.length_eq_zero_iff.mp (by omega)
    subst bits
    cases payloads with
    | nil => simp [readFields, frames]
    | cons p ps => cases p <;> simp [readFields, frames, field]
  | succ fuel ih =>
    cases bits with
    | nil =>
      cases payloads with
      | nil => simp [readFields, frames]
      | cons p ps => cases p <;> simp [readFields, frames, field]
    | cons b bs =>
      constructor
      · intro ran
        change ((readField (b :: bs)).bind fun (p, tail) =>
          (readFields fuel tail).bind fun ps => some (p :: ps)) = some payloads at ran
        simp only [Option.bind_eq_some_iff] at ran
        obtain ⟨⟨p, tail⟩, parsed, ps, more, same⟩ := ran
        have payloads_eq := Option.some.inj same
        subst payloads
        have input := (readField_exact _ _ _).mp parsed
        have shorter : tail.length < (b :: bs).length := input ▸ rest_lt_field p tail
        have rest := (ih tail ps (by omega)).mp more
        simp [frames, input, rest]
      · cases payloads with
        | nil => simp [frames]
        | cons p ps =>
          intro same
          have raw : b :: bs = field p (frames ps) := same
          have parsed := (readField_exact _ _ _).mpr raw
          have shorter : (frames ps).length < (b :: bs).length := raw ▸ rest_lt_field p (frames ps)
          have rest := (ih _ ps (by omega)).mpr rfl
          simp [readFields, parsed, rest]

private def running (input stack : Nat) : Nat := Nat.pair 1 (Nat.pair input stack)

private def readOne : Scalar := Scalar.mk GoalFieldCodeFast.reader (fun input =>
    GoalFieldCodeFast.result ((bitDecode input).bind readField)) GoalFieldCodeFast.reader_eval

private def remaining : Scalar := comp fst snd
private def stack : Scalar := comp snd snd

-- Handle the actual result of the shared reader exactly once. A failure clears
-- the whole sequence, so a parsed goal can never hide a malformed suffix.
private def consumeResult : Scalar :=
  let parsed := comp P4PairPredecessor.fast fst
  let rest := comp snd parsed
  let payload := comp fst parsed
  dispatch fst (lit 0)
    (pair (lit 1) (pair rest (comp inc (pair payload snd))))

private def nonempty : Scalar := comp consumeResult (pair (comp readOne remaining) stack)
private def step : Scalar := dispatch fst (lit 0) (dispatch remaining arg nonempty)
private def finish : Scalar := dispatch remaining stack (lit 0)

private def scan : Scalar :=
  comp finish (comp (repeatStep step) (pair (pair (lit 1) (pair arg (lit 0))) fst))

/-- The immutable object code reads the entire request, taking at most one
outer field step per original input bit. -/
def reader : Code := Scalar.code scan

private theorem consume_value (payload tail : Bits) (acc : Nat) :
    Scalar.value consumeResult (Nat.pair (GoalFieldCodeFast.result (some (payload, tail))) acc) =
      running (bitCode tail) (push acc payload) := by
  simp [consumeResult, dispatch_value, GoalFieldCodeFast.result, running, push, comp, fst, snd,
    P4PairPredecessor.fast_value, inc, pair, lit]

private theorem step_rejected : Scalar.value step 0 = 0 := by
  simp [step, dispatch_value, fst, lit]

private theorem finish_rejected : Scalar.value finish 0 = 0 := by
  simp [finish, dispatch_value, remaining, stack, comp, fst, snd]

private theorem step_empty (acc : Nat) :
    Scalar.value step (running 0 acc) = running 0 acc := by
  simp [step, dispatch_value, running, remaining, comp, fst, snd, arg]

private theorem finish_empty (acc : Nat) :
    Scalar.value finish (running 0 acc) = acc := by
  simp [finish, dispatch_value, running, remaining, stack, comp, fst, snd]

private theorem step_if_read (input acc : Nat) (raw : input ≠ 0) :
    Scalar.value step (running input acc) =
      Scalar.value consumeResult (Nat.pair (Scalar.value readOne input) acc) := by
  simp [step, dispatch_value, running, remaining, nonempty, stack, comp, fst, snd,
    arg, pair, raw]

private theorem no_field {input : Nat} (raw : input ≠ 0)
    (parsed : (bitDecode input).bind readField = none) (acc : Nat) :
    Scalar.value step (running input acc) = 0 := by
  rw [step_if_read input acc raw]
  simp [readOne, parsed, GoalFieldCodeFast.result, consumeResult, dispatch_value, fst, lit]

private theorem bits_nonzero (b : Bool) (bs : Bits) : bitCode (b :: bs) ≠ 0 := by
  intro zero
  have widths := congrArg (fun n : Nat => n.unpair.1) zero
  simp [bitCode] at widths

private theorem step_found (b : Bool) (bs payload tail : Bits)
    (parsed : readField (b :: bs) = some (payload, tail)) (acc : Nat) :
    Scalar.value step (running (bitCode (b :: bs)) acc) =
      running (bitCode tail) (push acc payload) := by
  rw [step_if_read _ _ (bits_nonzero b bs)]
  simpa only [readOne, (bitDecode_exact _ _).mpr rfl, Option.bind_some, parsed] using
    consume_value payload tail acc

private def result (parsed : Option (List Bits)) : Nat := (parsed.map pack).getD 0

private theorem scanBits (ticks : Nat) (bits : Bits) (acc : Nat) :
    Scalar.value finish ((Scalar.value step)^[ticks] (running (bitCode bits) acc)) =
      ((readFields ticks bits).map (fun payloads => payloads.foldl push acc)).getD 0 := by
  induction ticks generalizing bits acc with
  | zero =>
    cases bits with
    | nil => exact finish_empty acc
    | cons b bs =>
      simp [finish, dispatch_value, running, remaining, comp, fst, snd, readFields,
        lit, bits_nonzero]
  | succ ticks ih =>
    cases bits with
    | nil =>
      change Scalar.value finish ((Scalar.value step)^[ticks + 1] (running 0 acc)) = acc
      rw [Function.iterate_fixed (step_empty acc), finish_empty]
    | cons b bs =>
      rw [Function.iterate_succ_apply]
      cases parsed : readField (b :: bs) with
      | none =>
        rw [no_field (bits_nonzero b bs) (by
              rw [(bitDecode_exact _ _).mpr rfl, Option.bind_some, parsed]),
            Function.iterate_fixed step_rejected, finish_rejected]
        simp [readFields, parsed]
      | some fields =>
        rcases fields with ⟨payload, tail⟩
        rw [step_found b bs payload tail parsed, ih]
        cases rest : readFields ticks tail <;> simp [readFields, parsed, rest]

private theorem scanArgs (input : Nat) :
    Scalar.value scan input =
      Scalar.value finish ((Scalar.value step)^[input.unpair.1] (running input 0)) := by
  simp [scan, comp, repeatStep, pair, lit, arg, fst, running]

/-- This includes malformed numeric input, a missing terminator in any suffix,
and the zero-field input. All are completed rejections, encoded by zero. -/
theorem reader_eval (input : Nat) :
    reader.eval input = Part.some (result ((bitDecode input).bind fun bits =>
      readFields bits.length bits)) := by
  rw [reader, Scalar.correct, scanArgs]
  apply congrArg Part.some
  cases parsed : bitDecode input with
  | some bits =>
    simp only [Option.bind_some]
    have input_eq : input = bitCode bits := (bitDecode_exact _ _).mp parsed
    have width_eq : input.unpair.1 = bits.length := by
      rw [input_eq]
      simp [bitCode]
    rw [width_eq, input_eq]
    exact scanBits _ _ _
  | none =>
    have raw : input ≠ 0 := by
      intro eq
      subst input
      change some [] = none at parsed
      contradiction
    cases bound : input.unpair.1 with
    | zero =>
      simp [finish, dispatch_value, running, remaining, comp, fst, snd, lit, raw, result]
    | succ fuel =>
      rw [Function.iterate_succ_apply, no_field raw (by simp [parsed]),
        Function.iterate_fixed step_rejected, finish_rejected]
      rfl

theorem reader_frames (payloads : List Bits) :
    reader.eval (bitCode (frames payloads)) = Part.some (pack payloads) := by
  rw [reader_eval, (bitDecode_exact _ _).mpr rfl, Option.bind_some,
    (readFields_exact _ _ _ (Nat.le_refl _)).mpr rfl]
  rfl

private theorem pack_ne_zero (payloads : List Bits) (last : Bits) :
    pack (payloads ++ [last]) ≠ 0 := by simp [push]

private theorem pack_injective : Function.Injective pack := by
  intro first second same
  induction first using List.reverseRecOn generalizing second with
  | nil =>
    cases second using List.reverseRecOn with
    | nil => rfl
    | append_singleton before last =>
      exact (pack_ne_zero before last same.symm).elim
  | append_singleton before last ih =>
    cases second using List.reverseRecOn with
    | nil => exact (pack_ne_zero before last same).elim
    | append_singleton others final =>
      have both := congrArg pop same
      rw [pop_snoc, pop_snoc] at both
      have parts := Option.some.inj both
      have earlier_eq : pack before = pack others := congrArg Prod.snd parts
      have last_eq : last = final := congrArg Prod.fst parts
      rw [ih earlier_eq, last_eq]

/-- A nonzero output certifies an exact, nonempty ordered frame sequence. -/
theorem reader_success_iff (input : Nat) (payloads : List Bits) (nonempty : payloads ≠ []) :
    reader.eval input = Part.some (pack payloads) ↔ input = bitCode (frames payloads) := by
  constructor
  · intro ran
    rw [reader_eval] at ran
    have equality := Part.some_inj.mp ran
    have positive : pack payloads ≠ 0 := by
      cases payloads using List.reverseRecOn with
      | nil => contradiction
      | append_singleton before last => exact pack_ne_zero before last
    cases decoded : bitDecode input with
    | none => exact (positive (by simpa [decoded, result] using equality.symm)).elim
    | some bits =>
      have original := (bitDecode_exact _ _).mp decoded
      cases parsed : readFields bits.length bits with
      | none => exact (positive (by simpa [decoded, parsed, result] using equality.symm)).elim
      | some found =>
        have packed : pack found = pack payloads := by simpa [decoded, parsed, result] using equality
        have found_eq := pack_injective packed
        subst found
        rw [original, (readFields_exact _ _ _ (Nat.le_refl _)).mp parsed]
  · rintro rfl
    exact reader_frames payloads

/-- A bounded run can return this positive sequence exactly on its raw frame. -/
theorem evaln_success_iff (input : Nat) (payloads : List Bits) (nonempty : payloads ≠ []) :
    (∃ budget, reader.evaln budget input = some (pack payloads)) ↔
      input = bitCode (frames payloads) := by
  rw [← reader_success_iff _ _ nonempty, Part.eq_some_iff, Code.evaln_complete]
  rfl

theorem reader_rejects (input : Nat) (bad : ∀ first rest,
    input ≠ bitCode (frames (first :: rest))) : reader.eval input = Part.some 0 := by
  rw [reader_eval]
  apply congrArg Part.some
  cases decoded : bitDecode input with
  | none => rfl
  | some bits =>
    change result (readFields bits.length bits) = 0
    cases parsed : readFields bits.length bits with
    | none => rfl
    | some fields =>
      cases fields with
      | nil => rfl
      | cons first rest =>
        have original := (bitDecode_exact _ _).mp decoded
        have formatted := (readFields_exact _ _ _ (Nat.le_refl _)).mp parsed
        exact (bad first rest (original.trans (congrArg bitCode formatted))).elim

theorem reader_rejects_iff (input : Nat) :
    reader.eval input = Part.some 0 ↔
      ∀ first rest, input ≠ bitCode (frames (first :: rest)) := by
  constructor
  · intro rejected first rest accepted
    rw [accepted, reader_frames] at rejected
    have encoded_zero := Part.some_inj.mp rejected
    have nonzero : pack (first :: rest) ≠ 0 := by
      cases rest using List.reverseRecOn with
      | nil => simpa using pack_ne_zero [] first
      | append_singleton earlier last =>
        simpa only [List.cons_append, List.singleton_append] using pack_ne_zero (first :: earlier) last
    exact nonzero encoded_zero
  · exact reader_rejects input

private def typePayload (a : TypedSK.Ty) : Bits := encodeResult (.accepted a)

private theorem context_frames (context : List TypedSK.Ty) :
    contextFields context = frames (context.map typePayload) := by
  induction context with
  | nil => rfl
  | cons a context ih =>
    change field (typePayload a) (contextFields context) =
      field (typePayload a) (frames (context.map typePayload))
    rw [ih]

/-- The actual goal codec's goal is first, followed by the assumptions without
loss, duplication, sorting or conversion to a host verdict. -/
theorem reader_goal (context : List TypedSK.Ty) (goal : TypedSK.Ty) :
    reader.eval (TypedSKGoalCodec.encode context goal) =
      Part.some (pack ((goal :: context).map (fun ty => encodeResult (.accepted ty)))) := by
  change reader.eval (TypedSKGoalCodec.encode context goal) =
    Part.some (pack ((goal :: context).map typePayload))
  have same : TypedSKGoalCodec.encode context goal = bitCode (frames ((goal :: context).map typePayload)) := by
    change bitCode (field (typePayload goal) (contextFields context)) =
      bitCode (field (typePayload goal) (frames (context.map typePayload)))
    rw [context_frames]
  rw [same, reader_frames]

#print axioms reader_eval
#print axioms reader_success_iff
#print axioms evaln_success_iff
/-- The exact original input has a finite evaluator budget. This theorem
describes the canonical evaluator even when the direct host run is expensive. -/
theorem goal_evaln_exists (context : List TypedSK.Ty) (goal : TypedSK.Ty) :
    ∃ budget, reader.evaln budget (TypedSKGoalCodec.encode context goal) =
      some (pack ((goal :: context).map (fun ty => encodeResult (.accepted ty)))) := by
  have actual := Part.eq_some_iff.mp (reader_goal context goal)
  exact Code.evaln_complete.mp actual

#print axioms reader_goal
#print axioms reader_rejects_iff
#print axioms goal_evaln_exists

theorem pack_same (payloads : List Bits) : pack payloads = GoalFrameSequenceCode.pack payloads := rfl

end D5.S0.Rewriting.GoalFrameSequenceFast
