import D5.S0.Rewriting.TypedSKGoalCodec
import D5.S0.Rewriting.TypedSKRunCode
import PairHalf
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.TypeFieldAST

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKCodec (Bits Token encodeResult decodeResult putToken putTokens tyTokens)
open TypedSKValueCodec (bitCode bitDecode_exact)
open Lax51Proofs.RamToTM (bitsValue fixedBits)
open private Scalar Scalar.mk Scalar.code Scalar.value Scalar.correct
  arg lit inc fst snd comp pair repeatStep pred dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode

/-- Tagged numerical syntax. The two children occur in domain/codomain order. -/
def ast : Ty → Nat
  | .atom n => Nat.pair 0 n
  | .arr a b => Nat.pair 1 (Nat.pair (ast a) (ast b))

def success (a : Ty) : Nat := Nat.pair 1 (ast a)

theorem ast_injective : Function.Injective ast := by
  intro a
  induction a with
  | atom n =>
    intro b same
    cases b <;> simp_all [ast, Nat.pair_eq_pair]
  | arr a b left right =>
    intro t same
    cases t with
    | atom n => simp [ast, Nat.pair_eq_pair] at same
    | arr c d =>
      simp only [ast, Nat.pair_eq_pair, true_and] at same
      rw [left same.1, right same.2]

private inductive Mode where
  | start | first | second | third | unary (count : Nat)

private def modeNum : Mode → Nat
  | .start => Nat.pair 0 0
  | .first => Nat.pair 1 0
  | .second => Nat.pair 2 0
  | .third => Nat.pair 3 0
  | .unary n => Nat.pair 4 n

private def stackNum : List Ty → Nat
  | [] => 0
  | a :: tail => Nat.pair 1 (Nat.pair (ast a) (stackNum tail))

private abbrev Control := Mode × List Ty

private def controlNum (c : Control) : Nat := Nat.pair (modeNum c.1) (stackNum c.2)
private def tagged (c : Control) : Nat := Nat.pair 1 (controlNum c)

private def nextBit : Control → Bool → Option Control
  | (.start, _), true => some (.first, [])
  | (.first, stack), false => some (.second, stack)
  | (.second, stack), false => some (.third, stack)
  | (.third, stack), false => some (.unary 0, stack)
  | (.third, b :: a :: tail), true => some (.first, .arr a b :: tail)
  | (.unary n, stack), false => some (.first, .atom n :: stack)
  | (.unary n, stack), true => some (.unary (n + 1), stack)
  | _, _ => none

private def accepted : Control → Option Ty
  | (.first, [a]) => some a
  | _ => none

private def typeResult (r : Option Ty) : Nat := (r.map success).getD 0

private def mode : Scalar := comp fst snd
private def stack : Scalar := comp snd snd
private def phase : Scalar := comp fst mode
private def count : Scalar := comp snd mode
private def flag : Scalar := fst
private def mkState (next : Nat) (unary newStack : Scalar) : Scalar :=
  pair (lit 1) (pair (pair (lit next) unary) newStack)
private def headCode (st : Scalar) : Scalar := comp fst (comp snd st)
private def tailCode (st : Scalar) : Scalar := comp snd (comp snd st)
private def push (a st : Scalar) : Scalar := pair (lit 1) (pair a st)
private def wrap (tag : Nat) (payload : Scalar) : Scalar := pair (lit tag) payload
private def applyArrow : Scalar :=
  let tail := tailCode stack
  let arr := wrap 1 (pair (headCode tail) (headCode stack))
  dispatch (comp fst stack) (lit 0)
    (dispatch (comp fst tail) (lit 0) (mkState 1 (lit 0) (push arr (tailCode tail))))

private def bitStep : Scalar :=
  let p := comp pred phase
  let q := comp pred p
  let r := comp pred q
  dispatch phase
    (dispatch flag (lit 0) (mkState 1 (lit 0) (lit 0)))
    (dispatch p (dispatch flag (mkState 2 (lit 0) stack) (lit 0))
      (dispatch q (dispatch flag (mkState 3 (lit 0) stack) (lit 0))
        (dispatch r (dispatch flag (mkState 4 (lit 0) stack) applyArrow)
          (dispatch flag (mkState 1 (lit 0) (push (wrap 0 count) stack))
            (mkState 4 (comp inc count) stack)))))

private theorem bitStep_value (c : Control) (b : Bool) :
    Scalar.value bitStep (Nat.pair b.toNat (controlNum c)) = ((nextBit c b).map tagged).getD 0 := by
  rcases c with ⟨m, xs⟩
  cases m <;> cases b <;>
    simp only [bitStep, dispatch_value, phase, mode, stack, flag, count, comp, fst, snd,
      pred, controlNum, modeNum, Nat.unpair_pair, Bool.toNat_false, Bool.toNat_true,
      show 1 - 1 = (0 : Nat) by decide, show 2 - 1 = (1 : Nat) by decide,
      show 3 - 1 = (2 : Nat) by decide, show 4 - 1 = (3 : Nat) by decide,
      Nat.succ_ne_zero, ite_true, ite_false]
  all_goals
    simp only [mkState, wrap, push, tagged, controlNum, modeNum, nextBit, Option.map_some,
      Option.map_none, Option.getD_some, Option.getD_none, pair, lit, inc,
      Nat.unpair_pair, stackNum, ast]
  case third.true =>
    cases xs with
    | nil => simp [applyArrow, dispatch_value, stack, comp, fst, snd, stackNum, lit]
    | cons x xs =>
      cases xs <;> simp [applyArrow, dispatch_value, stack, tailCode, headCode, comp, fst, snd,
        pair, lit, mkState, wrap, push, stackNum, controlNum, tagged, modeNum, ast]

private def active (input : Nat) (c : Control) : Nat :=
  Nat.pair 1 (Nat.pair input (controlNum c))

private def payload : Scalar := comp fst snd
private def remainingWidth : Scalar := comp fst payload
private def remainingValue : Scalar := comp snd payload
private def control : Scalar := comp snd snd

private def rejoin : Scalar :=
  dispatch (comp fst snd) (lit 0) (pair (lit 1) (pair fst (comp snd snd)))

private def fromDivision : Scalar :=
  let previous := snd
  let remaining := pair (comp pred (comp remainingWidth previous)) (comp fst fst)
  let updated := comp bitStep (pair (comp snd fst) (comp control previous))
  comp rejoin (pair remaining updated)

private def advance : Scalar :=
  dispatch fst (lit 0) (dispatch remainingWidth arg
    (comp fromDivision (pair (comp P4PairHalf.halve remainingValue) arg)))

private def finishControl : Scalar :=
  let tag := comp fst (comp fst control)
  let st := comp snd control
  dispatch (comp pred tag)
    (dispatch tag (lit 0) (dispatch (comp fst st) (lit 0)
      (dispatch (comp fst (tailCode st)) (wrap 1 (headCode st)) (lit 0))))
    (lit 0)

private def finish : Scalar :=
  dispatch fst (lit 0) (dispatch remainingWidth (dispatch remainingValue finishControl
    (lit 0)) (lit 0))

private def startRegister : Scalar :=
  pair (lit 1) (pair arg (lit (controlNum (.start, []))))

private def machine : Scalar := comp finish (comp (repeatStep advance) (pair startRegister fst))

def reader : Code := Scalar.code machine

private def wire (bs : Bits) (high : Nat) : Nat :=
  Nat.pair bs.length (bitsValue bs + 2 ^ bs.length * high)

private theorem wire_nil (high : Nat) : wire [] high = Nat.pair 0 high := by
  simp [wire, bitsValue]

private theorem wire_cons (b : Bool) (bs : Bits) (high : Nat) :
    wire (b :: bs) high =
      Nat.pair (bs.length + 1) (2 * (bitsValue bs + 2 ^ bs.length * high) + b.toNat) := by
  simp only [wire, List.length_cons, bitsValue, Nat.bit_val, Nat.pow_succ]
  congr 1
  ring

private theorem step_live (b : Bool) (bs : Bits) (high : Nat) (c : Control) :
    Scalar.value advance (active (wire (b :: bs) high) c) =
      ((nextBit c b).map (active (wire bs high))).getD 0 := by
  have half (n : Nat) : (2 * n + b.toNat) / 2 = n := by cases b <;> simp; omega
  have low (n : Nat) : (2 * n + b.toNat) % 2 = b.toNat := by cases b <;> simp
  rw [wire_cons]
  simp only [advance, active, dispatch_value, remainingWidth, remainingValue, payload, comp,
    fst, snd, pair, lit, arg, id_eq, Nat.unpair_pair, Nat.succ_ne_zero, ite_false,
    P4PairHalf.halve_value, half, low]
  simp only [fromDivision, remainingWidth, payload, control, comp, pred, fst, snd,
    pair, Nat.unpair_pair, Nat.add_sub_cancel, bitStep_value]
  cases nextBit c b <;> simp [rejoin, dispatch_value, comp, fst, snd, pair, lit, tagged, wire, active]

private theorem step_dead : Scalar.value advance 0 = 0 := by
  simp [advance, dispatch_value, fst, lit]

private theorem finish_dead : Scalar.value finish 0 = 0 := by
  simp [finish, dispatch_value, fst, lit]

private theorem finish_live (c : Control) (high : Nat) :
    Scalar.value finish (active (wire [] high) c) = if high = 0 then typeResult (accepted c) else 0 := by
  rcases c with ⟨m, xs⟩
  simp only [finish, dispatch_value, active, wire_nil, remainingWidth, remainingValue,
    payload, comp, fst, snd, lit, Nat.unpair_pair, ite_true]
  by_cases h : high = 0
  · subst high
    cases m <;>
      simp [finishControl, dispatch_value, control, comp, fst, snd, lit, pred,
        controlNum, modeNum, accepted, typeResult]
    case first =>
      cases xs with
      | nil => rfl
      | cons a tail =>
        cases tail <;> simp [stackNum, wrap, tailCode, headCode, comp, fst, snd, lit, pair,
          success]
  · simp [h]

private def runBits (c : Control) : Bits → Option Control
  | [] => some c
  | b :: rest => (nextBit c b).bind fun next => runBits next rest

private theorem scan_live (bs : Bits) (high : Nat) (c : Control) :
    Scalar.value finish (((Scalar.value advance)^[bs.length]) (active (wire bs high) c)) =
      if high = 0 then typeResult ((runBits c bs).bind accepted) else 0 := by
  induction bs generalizing c with
  | nil => simpa [runBits] using finish_live c high
  | cons b bs ih =>
    rw [List.length_cons, Function.iterate_succ_apply, step_live]
    cases h : nextBit c b with
    | none => simp [runBits, h, Function.iterate_fixed step_dead, finish_dead, typeResult]
    | some next => simpa [runBits, h] using ih next

private theorem machine_wire (bs : Bits) (high : Nat) :
    reader.eval (wire bs high) =
      Part.some (if high = 0 then typeResult ((runBits (.start, []) bs).bind accepted) else 0) := by
  rw [reader, Scalar.correct]
  apply congrArg Part.some
  simp only [machine, comp, repeatStep, pair, startRegister, lit, fst, arg, id_eq, Nat.unpair_pair]
  simpa only [wire, active, Nat.unpair_pair] using scan_live bs high (.start, [])

open Lax51Proofs.RamToTM (fixedBits_length bitsValue_fixedBits)
open private putNat from D5.S0.Rewriting.TypedSKCodec

private theorem unary_bits (n : Nat) (rest : Bits) :
    putNat n rest = List.replicate n true ++ false :: rest := by
  induction n with
  | zero => rfl
  | succ n ih => simp [putNat, List.replicate_succ, ih]

private theorem packet_append (token : Token) (xs ys : Bits) :
    putToken token (xs ++ ys) = putToken token xs ++ ys := by
  cases token <;> simp [putToken, unary_bits, List.append_assoc]

private theorem packets_append (xs ys : List Token) :
    putTokens (xs ++ ys) = putTokens xs ++ putTokens ys := by
  induction xs with
  | nil => rfl
  | cons t xs ih => simp [putTokens, ih, packet_append]

private def emitted : List Ty → Bits
  | [] => []
  | t :: ts => emitted ts ++ putTokens (tyTokens t)

private def pending : Mode → Bits
  | .start | .first => []
  | .second => [false]
  | .third => [false, false]
  | .unary n => [false, false, false] ++ List.replicate n true

private def consumedBits : Control → Bits
  | (.start, _) => []
  | (m, s) => true :: (emitted s ++ pending m)

private theorem prefix_step {c d : Control} {b : Bool} (h : nextBit c b = some d) :
    consumedBits d = consumedBits c ++ [b] := by
  rcases c with ⟨m, xs⟩
  cases m <;> cases b <;> simp only [nextBit] at h
  all_goals
    first
    | contradiction
    | cases Option.some.inj h
      simp [consumedBits, pending, emitted, tyTokens, putTokens, putToken, unary_bits,
        List.replicate_succ', List.append_assoc]
    | cases xs with
      | nil => contradiction
      | cons b tail =>
        cases tail with
        | nil => contradiction
        | cons a tail =>
          cases Option.some.inj h
          simp [consumedBits, pending, emitted, tyTokens, packets_append, putTokens, putToken,
            List.append_assoc]

private theorem run_prefix {bs : Bits} {c d : Control} (h : runBits c bs = some d) :
    consumedBits d = consumedBits c ++ bs := by
  induction bs generalizing c with
  | nil =>
    cases Option.some.inj h
    simp
  | cons b bs ih =>
    obtain ⟨next, step, rest⟩ := Option.bind_eq_some_iff.mp h
    rw [ih rest, prefix_step step, List.append_assoc]
    rfl

private theorem run_append (bs tail : Bits) (c : Control) :
    runBits c (bs ++ tail) = (runBits c bs).bind (fun next => runBits next tail) := by
  induction bs generalizing c with
  | nil => rfl
  | cons b bs ih =>
    cases h : nextBit c b <;> simp [runBits, h, ih]

private theorem unary_complete (n k : Nat) (stack : List Ty) :
    runBits (.unary k, stack) (List.replicate n true ++ [false]) =
      some (.first, .atom (k + n) :: stack) := by
  induction n generalizing k with
  | zero => rfl
  | succ n ih =>
    rw [List.replicate_succ]
    change runBits (.unary (k + 1), stack) (List.replicate n true ++ [false]) = _
    rw [ih]
    congr 4
    omega

private theorem type_complete (ty : Ty) (stack : List Ty) :
    runBits (.first, stack) (putTokens (tyTokens ty)) = some (.first, ty :: stack) := by
  induction ty generalizing stack with
  | atom n =>
    simp only [tyTokens, putTokens, putToken, unary_bits]
    change runBits (.unary 0, stack) (List.replicate n true ++ [false]) = _
    simpa using unary_complete n 0 stack
  | arr a b ha hb =>
    simp only [tyTokens, packets_append, run_append, ha, hb, Option.bind_some]
    rfl

private def parse (bits : Bits) : Option Ty := (runBits (.start, []) bits).bind accepted

private theorem parse_exact (bits : Bits) (ty : Ty) :
    parse bits = some ty ↔ bits = encodeResult (.accepted ty) := by
  constructor
  · intro h
    obtain ⟨c, run, final⟩ := Option.bind_eq_some_iff.mp h
    have prefixRun := run_prefix run
    rcases c with ⟨m, xs⟩
    cases m <;> try contradiction
    cases xs with
    | nil => contradiction
    | cons a tail =>
      cases tail with
      | nil =>
        have same : a = ty := Option.some.inj final
        subst a
        simpa [consumedBits, pending, emitted, encodeResult] using prefixRun.symm
      | cons b tail => contradiction
  · rintro rfl
    change (runBits (.first, []) (putTokens (tyTokens ty))).bind accepted = _
    rw [type_complete]
    rfl

/-- The fixed object code consumes a single field in its original width/value
coordinate, including the original acceptance flag and postfix token syntax. -/
theorem reader_eval (input : Nat) :
    reader.eval input = Part.some (typeResult ((TypedSKValueCodec.bitDecode input).bind fun bits =>
      match decodeResult bits with
      | some (.accepted a) => some a
      | _ => none)) := by
  let w := input.unpair.1
  let v := input.unpair.2
  let bits := fixedBits w v
  have asWire : wire bits (v / 2 ^ w) = input := by
    simp only [wire, bits, fixedBits_length, bitsValue_fixedBits,
      Nat.mod_add_div, w, v, Nat.pair_unpair]
  rw [← asWire, machine_wire, asWire]
  have positive : 0 < 2 ^ w := by positivity
  by_cases valid : v < 2 ^ w
  · have high : v / 2 ^ w = 0 := Nat.div_eq_of_lt valid
    have decoded : TypedSKValueCodec.bitDecode input = some bits := by
      simp [TypedSKValueCodec.bitDecode, w, v, bits, valid]
    rw [high, ite_eq_left rfl, decoded, Option.bind_some]
    congr 2
    change parse bits = _
    cases h : decodeResult bits with
    | none =>
      cases parsed : parse bits with
      | none => rfl
      | some a =>
        have canonical := (parse_exact _ _).mp parsed
        have := (TypedSKCodec.decodeResult_exact _ _).mpr canonical
        simp [h] at this
    | some result =>
      cases result with
      | accepted a => exact (parse_exact _ _).mpr ((TypedSKCodec.decodeResult_exact _ _).mp h)
      | malformed | rejected =>
        cases parsed : parse bits with
        | none => rfl
        | some a =>
          have canonical := (parse_exact _ _).mp parsed
          have := (TypedSKCodec.decodeResult_exact _ _).mpr canonical
          simp [h] at this
  · have high : v / 2 ^ w ≠ 0 := Nat.ne_of_gt (Nat.div_pos (Nat.le_of_not_gt valid) positive)
    have decoded : TypedSKValueCodec.bitDecode input = none := by
      simp [TypedSKValueCodec.bitDecode, w, v, valid]
    rw [ite_eq_right high, decoded]
    rfl

theorem reader_field (input : Nat) (ty : Ty) :
    reader.eval input = Part.some (success ty) ↔
      input = bitCode (encodeResult (.accepted ty)) := by
  rw [reader_eval, Part.some_inj]
  cases decoded : TypedSKValueCodec.bitDecode input with
  | none =>
    simp only [Option.bind_none, typeResult, Option.map_none, Option.getD_none]
    constructor
    · simp [success, Nat.pair]; split <;> omega
    · intro same
      have := (bitDecode_exact _ _).mpr same
      simp [decoded] at this
  | some bits =>
    simp only [Option.bind_some]
    constructor
    · intro result
      cases h : decodeResult bits with
      | none =>
        simp [h, typeResult, success, Nat.pair] at result; split at result <;> omega
      | some r =>
        cases r with
        | malformed | rejected =>
          simp [h, typeResult, success, Nat.pair] at result; split at result <;> omega
        | accepted a =>
          simp only [h, typeResult, Option.map_some, Option.getD_some, success, Nat.pair_eq_pair,
            true_and] at result
          rw [← ast_injective result]
          exact ((bitDecode_exact _ _).mp decoded).trans
            (congrArg bitCode ((TypedSKCodec.decodeResult_exact _ _).mp h))
    · intro same
      have eq : bits = encodeResult (.accepted ty) :=
        Option.some.inj (decoded.symm.trans ((bitDecode_exact _ _).mpr same))
      simp [eq, TypedSKCodec.decodeResult_encodeResult, typeResult]

theorem reader_rejects (input : Nat) :
    reader.eval input = Part.some 0 ↔ ∀ ty, input ≠ bitCode (encodeResult (.accepted ty)) := by
  have nonzero (ty : Ty) : success ty ≠ 0 := by
    intro h
    have eq := congrArg (fun n : Nat => n.unpair.1) h
    simp [success] at eq
  constructor
  · intro rejected ty input_eq
    have positive := (reader_field input ty).mpr input_eq
    exact nonzero ty (Part.some_inj.mp (positive.symm.trans rejected))
  · intro bad
    cases h : TypedSKValueCodec.bitDecode input with
    | none => simp [reader_eval, h, typeResult]
    | some bits =>
      cases h' : decodeResult bits with
      | none => simp [reader_eval, h, h', typeResult]
      | some r =>
        cases r with
        | malformed | rejected => simp [reader_eval, h, h', typeResult]
        | accepted a =>
          exact (bad a (((bitDecode_exact _ _).mp h).trans (congrArg bitCode
            ((TypedSKCodec.decodeResult_exact _ _).mp h')))).elim

/-- Exact recovery by the actual bounded evaluator when an adequate budget exists. -/
theorem evaln_field (input : Nat) (ty : Ty) :
    (∃ budget, reader.evaln budget input = some (success ty)) ↔
      input = bitCode (encodeResult (.accepted ty)) := by
  rw [← reader_field, Part.eq_some_iff, Code.evaln_complete]
  rfl

#print axioms reader_eval
#print axioms reader_field
#print axioms reader_rejects
#print axioms evaln_field

end D5.S0.Rewriting.TypeFieldAST
