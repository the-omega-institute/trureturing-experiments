import TypeFieldAST
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.TypeFieldSequence

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKCodec (Bits encodeResult decodeResult)
open TypedSKValueCodec (bitCode bitDecode bitDecode_exact)
open private Scalar Scalar.mk Scalar.code Scalar.value Scalar.correct
  arg lit inc fst snd comp pair repeatStep pred dispatch dispatch_value comp_eval pair_eval left_eval
  from D5.S0.Rewriting.TypedSKRunCode
open private field typeField contextFields rest_lt_field from D5.S0.Rewriting.TypedSKGoalCodec
open TypeFieldAST (ast success)
open private typeResult from TypeFieldAST

/-- Prefix a recovered AST. Zero represents the empty sequence. -/
private def cons (ty tail : Nat) : Nat := Nat.pair 1 (Nat.pair ty tail)

def pack : List Ty → Nat
  | [] => 0
  | ty :: tail => cons (ast ty) (pack tail)

theorem pack_nonempty (a : Ty) (Γ : List Ty) : pack (a :: Γ) ≠ 0 := by
  intro h
  have tag := congrArg (fun n : Nat => n.unpair.1) h
  simp [pack, cons] at tag

theorem pack_injective : Function.Injective pack := by
  intro xs
  induction xs with
  | nil =>
    intro ys h
    cases ys with
    | nil => rfl
    | cons y ys => exact (pack_nonempty y ys h.symm).elim
  | cons x xs ih =>
    intro ys h
    cases ys with
    | nil => exact (pack_nonempty x xs h).elim
    | cons y ys =>
      simp only [pack, cons, Nat.pair_eq_pair, true_and] at h
      rw [TypeFieldAST.ast_injective h.1, ih h.2]

private def result (raw : Nat) : Nat :=
  ((bitDecode raw).bind fun bits =>
    match decodeResult bits with
    | some (.accepted a) => some (success a)
    | _ => none).getD 0

private def decoder : Scalar := Scalar.mk TypeFieldAST.reader result (by
  intro raw
  rw [TypeFieldAST.reader_eval]
  simp [result, typeResult]
  cases bitDecode raw with
  | none => rfl
  | some bits =>
    cases h : decodeResult bits with
    | none => simp [h]
    | some r => cases r <;> simp [h])
private def live (raw accumulated : Nat) : Nat := Nat.pair 1 (Nat.pair raw accumulated)
private def rem : Scalar := comp fst snd
private def acc : Scalar := comp snd snd
private def popRaw : Scalar := comp pred rem
private def consume : Scalar :=
  let output := fst
  let ast := comp snd output
  let prior := comp fst snd
  let old := comp snd snd
  dispatch output (lit 0) (pair (lit 1) (pair prior (pair (lit 1) (pair ast old))))
private def step : Scalar :=
  dispatch fst (lit 0) (dispatch rem arg
    (comp consume (pair (comp decoder (comp fst popRaw)) (pair (comp snd popRaw) acc))))
private def finish : Scalar := dispatch rem acc (lit 0)
private def recover : Scalar :=
  comp finish (comp (repeatStep step) (pair (pair (lit 1) (pair fst (lit 0))) snd))

/-- Input coordinates are the raw sequence and the maximum number of fields. -/
def fields : Code := Scalar.code recover

private theorem step_dead : Scalar.value step 0 = 0 := by
  simp [step, dispatch_value, fst, lit]

private theorem step_empty (acc : Nat) : Scalar.value step (live 0 acc) = live 0 acc := by
  simp [step, live, rem, comp, fst, snd, dispatch_value, arg]

private theorem finish_empty (stored : Nat) : Scalar.value finish (live 0 stored) = stored := by
  simp [finish, live, rem, comp, fst, snd, dispatch_value, acc]

private theorem finish_dead : Scalar.value finish 0 = 0 := by
  simp [finish, rem, acc, comp, fst, snd, dispatch_value]

private theorem step_snoc (before : List Bits) (payload : Bits) (accumulated : Nat) :
    Scalar.value step (live (GoalFrameSequenceCode.pack (before ++ [payload])) accumulated) =
      if result (bitCode payload) = 0 then 0 else
        live (GoalFrameSequenceCode.pack before) (cons (result (bitCode payload)).unpair.2 accumulated) := by
  rw [GoalFrameSequenceCode.pack_snoc]
  change Scalar.value step
    (live (Nat.pair (bitCode payload) (GoalFrameSequenceCode.pack before) + 1) accumulated) = _
  simp only [step, live, rem, acc, popRaw, comp, fst, snd, dispatch_value, Nat.unpair_pair,
    Nat.succ_ne_zero, ite_false, pred, Nat.add_sub_cancel, pair, decoder]
  simp [consume, dispatch_value, comp, fst, snd, lit, pair, cons]

private def parse (bits : Bits) : Option Ty :=
  match decodeResult bits with
  | some (.accepted a) => some a
  | _ => none

private theorem parse_code (bits : Bits) :
    result (bitCode bits) = ((parse bits).map success).getD 0 := by
  unfold result parse
  rw [(bitDecode_exact _ _).mpr rfl, Option.bind_some]
  cases decodeResult bits with
  | none => rfl
  | some value => cases value <;> rfl

private theorem mapM_snoc (before : List Bits) (payload : Bits) :
    (before ++ [payload]).mapM parse = (parse payload).bind (fun a =>
      (before.mapM parse).map (· ++ [a])) := by
  induction before with
  | nil => cases h : parse payload <;> simp [List.mapM_cons, List.mapM_nil, pure, bind, h]
  | cons b before ih =>
    simp only [List.cons_append, List.mapM_cons]
    cases h : parse b <;> cases h' : parse payload <;> cases h'' : before.mapM parse <;>
      simp [ih, h', h'', pure, bind]

private theorem scan (payloads : List Bits) (bound : Nat) (enough : payloads.length ≤ bound)
    (suffix : List Ty) :
    Scalar.value finish (((Scalar.value step)^[bound])
      (live (GoalFrameSequenceCode.pack payloads) (pack suffix))) =
      ((payloads.mapM parse).map (fun xs => pack (xs ++ suffix))).getD 0 := by
  induction payloads using List.reverseRecOn generalizing bound suffix with
  | nil =>
    change Scalar.value finish (((Scalar.value step)^[bound]) (live 0 (pack suffix))) = pack suffix
    rw [Function.iterate_fixed (step_empty _), finish_empty]
  | append_singleton before payload ih =>
    cases bound with
    | zero => simp at enough
    | succ n =>
      have shorter : before.length ≤ n := by simpa using enough
      rw [Function.iterate_succ_apply, step_snoc, parse_code, mapM_snoc]
      cases h : parse payload with
      | none =>
        simp [Function.iterate_fixed step_dead, finish_dead]
      | some a =>
        have nz : success a ≠ 0 := by
          intro same
          have tag := congrArg (fun x : Nat => x.unpair.1) same
          simp [success] at tag
        simp only [Option.map_some, Option.getD_some, nz, ite_false, Option.bind_some]
        have value : (success a).unpair.2 = ast a := Nat.unpair_pair 1 (ast a) |> congrArg Prod.snd
        rw [value]
        have state : cons (ast a) (pack suffix) = pack (a :: suffix) := rfl
        rw [state, ih n shorter (a :: suffix)]
        cases before.mapM parse <;> simp [List.append_assoc]

/-- The same numeric program rejects a bad field anywhere, including after
valid fields. An adequate count preserves the goal and each assumption. -/
theorem fields_eval (payloads : List Bits) (bound : Nat) (enough : payloads.length ≤ bound) :
    fields.eval (Nat.pair (GoalFrameSequenceCode.pack payloads) bound) =
      Part.some (((payloads.mapM parse).map pack).getD 0) := by
  rw [fields, Scalar.correct]
  apply congrArg Part.some
  simp only [recover, comp, repeatStep, pair, lit, fst, snd, Nat.unpair_pair]
  have done := scan payloads bound enough []
  simp only [List.append_nil] at done
  exact done


private theorem context_width (Γ : List Ty) : Γ.length ≤ (contextFields Γ).length := by
  induction Γ with
  | nil => exact Nat.zero_le _
  | cons a Γ ih =>
    change Γ.length + 1 ≤ (field (encodeResult (.accepted a)) (contextFields Γ)).length
    have strict := rest_lt_field (encodeResult (.accepted a)) (contextFields Γ)
    omega

private theorem decode_fields (types : List Ty) :
    (types.map (fun a => encodeResult (.accepted a))).mapM parse = some types := by
  induction types with
  | nil => rfl
  | cons a types ih =>
    simp [List.mapM_cons, parse, TypedSKCodec.decodeResult_encodeResult, ih, pure, bind]


/-- The ordinary request feeds the original reader result to the field decoder.
The second register takes the unchanged original width as its iteration bound. -/
def reader : Code :=
  .comp fields (.pair GoalFrameSequenceCode.reader (.left))

theorem reader_goal (Γ : List Ty) (a : Ty) :
    reader.eval (TypedSKGoalCodec.encode Γ a) = Part.some (pack (a :: Γ)) := by
  rw [reader, comp_eval, pair_eval, GoalFrameSequenceCode.reader_goal]
  simp only [left_eval, Part.bind_some, Part.map_some]
  have originalWidth : (a :: Γ).length ≤ (TypedSKGoalCodec.encode Γ a).unpair.1 := by
    have strict := rest_lt_field (encodeResult (.accepted a)) (contextFields Γ)
    have ctx := context_width Γ
    change Γ.length + 1 ≤ (bitCode (typeField a (contextFields Γ))).unpair.1
    simp only [bitCode, Nat.unpair_pair, typeField]
    omega
  rw [fields_eval _ _ (by simpa using originalWidth), decode_fields]
  rfl

#print axioms fields_eval
#print axioms reader_goal

end D5.S0.Rewriting.TypeFieldSequence
