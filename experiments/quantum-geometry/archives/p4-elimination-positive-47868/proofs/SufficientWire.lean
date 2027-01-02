import FuelWitness
import FixedUnified
import Join

set_option autoImplicit false
namespace D5.S0.Rewriting.P4SufficientHypothesis
open Nat.Partrec (Code)
open TypedSK (Ty Term)
open TypedSKCodec (encodeInput putTokens contextTokens termTokens)
open TypedSKValueCodec (bitCode)
open TypedSKGoalCodec (encode decode decode_exact)
open TypedSKProofSearch (search)
open TypedSKProofAcceptance (Evidence)
open TypedSKExecutableAcceptance (accept)
open P4PositiveEndpoint (singletonInput singleton_input)
open private once off on from UnifiedDispatch
open private cat cat_exact from ProofTermFrames
open private packets_append from TypeFieldAST
open private body termCode from D5.S0.Rewriting.TypedSKProofWire
open private powerOfTwo power_value from BitmapRoundCode
open private equalFlag equalFlag_value from PairBoundaryCode
open private Scalar.code Scalar.value Scalar.correct lit fst snd pair comp add add_value
  comp_eval pair_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode

def raw : Nat := encode [atom] atom

private def sameFields : Code :=
  .comp (Scalar.code equalFlag) (.pair TypeFieldSequenceShell.reader (Scalar.code (lit (TypeFieldSequence.pack [atom, atom]))))

private theorem sameFields_on (raw fields : Nat)
    (parsed : TypeFieldSequenceShell.reader.eval raw = Part.some fields) :
    sameFields.eval raw = Part.some (if fields = TypeFieldSequence.pack [atom,atom] then 1 else 0) := by
  simp only [sameFields, comp_eval, pair_eval, parsed, Part.bind_some, Part.map_some,
    Scalar.correct, lit, Code.eval_const, equalFlag_value]

theorem scope_exact (n : Nat) :
    sameFields.eval n = Part.some (if n = raw then 1 else 0) := by
  cases h : decode n with
  | none =>
    have wrong : n ≠ raw := by
      intro eq
      rw [(decode_exact n [atom] atom).mpr eq] at h
      contradiction
    have nz := TypeFieldSequence.pack_nonempty atom [atom]
    rw [sameFields_on _ _ (P4NegativeIngress.reader_malformed n h), ite_eq_right wrong, ite_eq_right (Ne.symm nz)]
  | some fields =>
    obtain ⟨Γ,a⟩ := fields
    have eq := (decode_exact _ _ _).1 h
    subst n
    rw [sameFields_on _ _ (TypeFieldSequenceShell.reader_goal Γ a)]
    have agree : TypeFieldSequence.pack (a :: Γ) = TypeFieldSequence.pack [atom,atom] ↔
        encode Γ a = raw := by
      constructor
      · intro same
        have list := TypeFieldSequence.pack_injective same
        injection list with one rest
        subst a
        subst Γ
        rfl
      · intro same
        have read := (decode_exact (encode Γ a) [atom] atom).mpr same
        have pairEq := Option.some.inj (h.symm.trans read)
        injection pairEq with rest one
        subst a
        subst Γ
        rfl
    simp only [agree]

/-- Reuse the term payload returned by the original chosen hypothesis.
For both term fields add only the canonical empty-context token. -/
private def closedTerm := comp cat
  (pair (lit (bitCode (putTokens (contextTokens [])))) snd)

/-- On the admitted shape, the context contributes its grammar width.
The remaining width is read from the actual variable token payload. -/
private def sourceBudget := comp powerOfTwo
  (add (lit (putTokens (contextTokens [atom])).length) (comp fst snd))

private def gathered : Code :=
  .pair (.pair .left (Scalar.code closedTerm)) (Scalar.code sourceBudget)

-- Input is ((original request, computed closed term code), computed fuel).
private def finish :=
  let t := comp snd fst
  pair (comp fst fst) (pair (lit 0) (pair t (pair t (pair snd snd))))

private def positiveBody : Code := .comp (Scalar.code finish) (.comp gathered singletonInput)

def positive : Code := .comp (once positiveBody) (.pair .id sameFields)

theorem frame_budget (t : Term) :
    (Scalar.code sourceBudget).eval (Nat.pair raw (bitCode (putTokens (termTokens t)))) =
      Part.some (2 ^ (encodeInput [atom] t).length) := by
  rw [Scalar.correct]
  simp [sourceBudget, comp, power_value, add_value, lit, fst, snd,
    bitCode, encodeInput, packets_append]

theorem closed_term (t : Term) :
    (Scalar.code closedTerm).eval (Nat.pair raw (bitCode (putTokens (termTokens t)))) =
      Part.some (bitCode (encodeInput [] t)) := by
  rw [Scalar.correct]
  simp only [closedTerm, comp, pair, lit, snd, Nat.unpair_pair, cat_exact, encodeInput, packets_append]

theorem produced :
    positive.eval raw = Part.some (TypedSKProofWire.encode [atom] atom term proof) := by
  have source : singletonInput.eval raw =
      Part.some (Nat.pair raw (bitCode (putTokens (termTokens term)))) := singleton_input atom
  simp only [positive, comp_eval, pair_eval, Code.eval_id, scope_exact, ite_true,
    Part.bind_some, Part.map_some, on, positiveBody, source, gathered,
    closed_term, frame_budget, left_eval, Nat.unpair_pair]
  rw [Scalar.correct]
  simp only [finish, pair, comp, fst, snd, lit, Nat.unpair_pair,
    TypedSKProofWire.encode, body, termCode, proof, budget, width, raw]

theorem rejected (n : Nat) (different : n ≠ raw) :
    positive.eval n = Part.some 0 := by
  simp only [positive, comp_eval, pair_eval, Code.eval_id, scope_exact, different, ite_false,
    Part.bind_some, Part.map_some, off]

/-- Same P4 positive producer slot and same fixed negative producer. -/
def code : Code := P4UnifiedDispatch.route positive P4StreamingBody.wire

theorem routed (seen : accept [atom] term atom ⟨11916,11199,term⟩ = .ok ()) :
    let out := TypedSKProofWire.encode [atom] atom term proof
    code.eval raw = Part.some out ∧ TypedSKProofWire.decode [atom] atom out = some (term,proof) ∧
      accept [atom] term atom proof = .ok () := by
  have yes : search [atom] atom = true := by
    exact (TypedSKProofSearch.search_iff_derives _ _).2 (.hyp (by simp))
  exact P4UnifiedDispatch.positive_wire _ _ _ _ _ _ yes produced (enough_of_original seen)

#print axioms scope_exact
#print axioms produced
#print axioms rejected
#print axioms routed
end D5.S0.Rewriting.P4SufficientHypothesis
