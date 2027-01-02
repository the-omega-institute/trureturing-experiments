import SharedAtomShape

set_option autoImplicit false
namespace D5.S0.Rewriting.P4SharedAtom
open Nat.Partrec (Code)
open TypedSK (Ty Term HasType)
open TypedSKCodec (encodeInput contextTokens termTokens putTokens)
open TypedSKGoalCodec (encode decode)
open TypedSKValueCodec (bitCode)
open TypedSKProofAcceptance (Evidence readRun)
open TypedSKExecutableAcceptance (accept checkingTarget normalizingTarget)
open private successful_observation_stable from D5.S0.Rewriting.TypedSKProofAcceptance
open private body termCode from D5.S0.Rewriting.TypedSKProofWire
open private packets_append from TypeFieldAST
open private putNat from D5.S0.Rewriting.TypedSKCodec
open private once off on from UnifiedDispatch
open private cat cat_exact from ProofTermFrames
open private powerOfTwo power_value from BitmapRoundCode
open private Scalar.code Scalar.value Scalar.correct lit fst snd pair arg inc comp add add_value positive
  comp_eval pair_eval left_eval right_eval zero_eval from D5.S0.Rewriting.TypedSKRunCode

abbrev var : Term := .var 0
def frameWidth (i : Nat) : Nat := (encodeInput [Ty.atom i] var).length
def budget (i : Nat) : Nat := 2 ^ frameWidth i
def evidence (i : Nat) : Evidence := ⟨budget i,budget i,var⟩

private theorem unary_width (i : Nat) :
    (TypedSKCodec.putToken (.atom i) []).length = i+4 := by
  unfold TypedSKCodec.putToken
  suffices h : ∀ n, (putNat n []).length = n+1 by simp [h]
  intro n
  induction n with
  | zero => rfl
  | succ n ih => simp only [putNat, List.length_cons, ih]

theorem frame_width (i : Nat) : frameWidth i = i + 14 := by
  have a := unary_width i
  change (putTokens [.atom i]).length = i+4 at a
  simp only [frameWidth, encodeInput, contextTokens, termTokens, TypedSKCodec.tyTokens,
    packets_append, List.length_append, a]
  change 3 + (i+4 + 3) + 4 = i+14
  omega

/-- Only the immediate hypothesis proved by the shape contributes a postfix.
The actual token object supplies the variable and is evaluated exactly once. -/
private def fromHypothesis : Code :=
  .pair .id (.comp P4ProofTermFrames.variableFrame .zero)

private def closedTerm := comp cat (pair (lit (bitCode (putTokens (contextTokens [])))) snd)
private def inputWidth := add (add (comp snd fst) (lit 9)) (comp fst snd)
private def budgetCode := comp powerOfTwo inputWidth
private def gather : Code :=
  .pair (.pair (.comp .left .left) (Scalar.code closedTerm)) (Scalar.code budgetCode)

private def finish :=
  let t := comp snd fst
  pair (comp fst fst) (pair (lit 0) (pair t (pair t (pair snd snd))))

private def emit : Code := .comp (Scalar.code finish) (.comp gather fromHypothesis)

private def tagFlag : Code := .comp (Scalar.code positive) .right

/-- Receipt packet is (same raw, selected atom index + 1); zero skips the builder. -/
def code : Code := .comp (.comp (once emit) (.pair .id tagFlag)) packet

private theorem flag_exact (raw label : Nat) :
    tagFlag.eval (Nat.pair raw label) = Part.some (if label = 0 then 0 else 1) := by
  rw [tagFlag, comp_eval, right_eval, Nat.unpair_pair, Part.bind_some, Scalar.correct]
  rfl

private theorem emit_exact (raw i : Nat) :
    emit.eval (Nat.pair raw (i+1)) =
      Part.some (Nat.pair raw (Nat.pair 0 (body var (evidence i)))) := by
  have input : fromHypothesis.eval (Nat.pair raw (i+1)) =
      Part.some (Nat.pair (Nat.pair raw (i+1)) (bitCode (putTokens (termTokens var)))) := by
    simp only [fromHypothesis, pair_eval, Code.eval_id, comp_eval, Part.bind_some,
      zero_eval, P4ProofTermFrames.var_frame, Part.map_some]
  simp only [emit, comp_eval, input, Part.bind_some, gather, pair_eval, left_eval, Nat.unpair_pair,
    Part.map_some, Scalar.correct, closedTerm, comp, pair, lit, snd, cat_exact, Code.eval_const, right_eval]
  rw [← packets_append]
  change Part.some (Scalar.value finish (Nat.pair (Nat.pair raw (bitCode (encodeInput [] var)))
    (Scalar.value budgetCode (Nat.pair (Nat.pair raw (i+1)) (bitCode (putTokens (termTokens var))))))) = _
  simp only [budgetCode, inputWidth, comp, power_value, add_value, snd, fst, lit, Nat.unpair_pair, bitCode]
  rw [show (putTokens (termTokens var)).length = 4 from rfl, show i+1+9+4 = i+14 by omega]
  simp only [finish, pair, comp, fst, snd, lit, Nat.unpair_pair, body, termCode, evidence, budget, frame_width,
    bitCode]

theorem produces (i : Nat) :
    code.eval (encode [.atom i] (.atom i)) =
      Part.some (TypedSKProofWire.encode [.atom i] (.atom i) var (evidence i)) := by
  simp only [code, comp_eval, packet_atom, Part.bind_some, pair_eval, Code.eval_id, flag_exact,
    Nat.succ_ne_zero, ite_false, Part.map_some, on, emit_exact, TypedSKProofWire.encode]

theorem malformed (raw : Nat) (bad : decode raw = none) : code.eval raw = Part.some 0 := by
  simp only [code, comp_eval, packet_bad raw bad, Part.bind_some, pair_eval, Code.eval_id, flag_exact,
    ite_true, Part.map_some, off]

theorem outside_shape (Γ : List Ty) (a : Ty)
    (outside : ∀ i, Γ ≠ [Ty.atom i] ∨ a ≠ .atom i) : code.eval (encode Γ a) = Part.some 0 := by
  simp only [code, comp_eval, packet_on, tag_zero_outside Γ a outside, Part.bind_some,
    pair_eval, Code.eval_id, flag_exact, ite_true, Part.map_some, off]

/-- This fast path selects exactly the original hypothesis result, so the
original positive decision is unchanged on its entire recognized domain. -/
theorem original_decision (i : Nat) : TypedSKProofSearch.search [.atom i] (.atom i) = true :=
  (TypedSKProofSearch.search_iff_derives _ _).2 (.hyp (by simp))

/-- Each index carries a separate obligation at the actual two L3 traces. -/
theorem accepted_at (i check eval : Nat)
    (checkEnough : check ≤ budget i) (evalEnough : eval ≤ budget i)
    (seen : accept [.atom i] var (.atom i) ⟨check,eval,var⟩ = .ok ()) :
    let raw := encode [Ty.atom i] (.atom i)
    let wire := TypedSKProofWire.encode [.atom i] (.atom i) var (evidence i)
    code.eval raw = Part.some wire ∧
      TypedSKProofWire.decode [.atom i] (.atom i) wire = some (var,evidence i) ∧
      accept [.atom i] var (.atom i) (evidence i) = .ok () := by
  let replay := TypedSKProofAcceptance.replay_iff checkingTarget normalizingTarget [.atom i] var (.atom i)
  obtain ⟨c,n⟩ := (replay ⟨check,eval,var⟩).1 seen
  refine ⟨produces i,(TypedSKProofWire.decode_exact _ _ _ _ _).2 rfl,(replay _).2 ?_⟩
  exact ⟨by simpa only [evidence, Nat.add_sub_of_le checkEnough] using
      successful_observation_stable checkingTarget _ check (budget i-check) _ c,
    by simpa only [evidence, Nat.add_sub_of_le evalEnough] using
      successful_observation_stable normalizingTarget _ eval (budget i-eval) _ n⟩

#print axioms produces
#print axioms malformed
#print axioms outside_shape
#print axioms original_decision
#print axioms accepted_at
end D5.S0.Rewriting.P4SharedAtom
