import EvalLaws
import Strip
import Batteries.Tactic.OpenPrivate
set_option autoImplicit false
namespace D5.S0.Rewriting.P4PositiveEndpoint
open Nat.Partrec (Code)
open TypedSK (Ty Term)
open TypedSKCodec (Bits encodeInput encodeResult putTokens contextTokens)
open TypedSKValueCodec (bitCode packRun)
open TypedSKProofEvidence (extract)
open TypedSKProofAcceptance (Evidence)
open TypedSKGoalCodec (encode)
open P4FirstReplay (both extract_replay)
open private Scalar Scalar.mk Scalar.code Scalar.value Scalar.correct arg lit fst snd inc comp pair
  dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode
open private equalFlag equalFlag_value from PairBoundaryCode
open private nextField next_exact width from Prefix

private def inputKey : Scalar := comp fst fst
private def inputWidth : Scalar := comp snd fst
private def frame : Scalar := comp fst snd
private def results : Scalar := comp snd snd
private def check : Scalar := comp fst results
private def normalize : Scalar := comp snd results
private def testClaim : Scalar := comp equalFlag
  (pair (comp snd check) (pair (lit 5) (comp fst (comp nextField inputKey))))
private def testNormal : Scalar := comp equalFlag
  (pair (comp fst (comp snd normalize)) (lit 5))

private def emit : Scalar :=
  let subject := comp strip (pair inputWidth frame)
  let normal := comp strip (pair inputWidth (comp snd (comp snd normalize)))
  let fuels := pair (comp fst check) (comp fst normalize)
  pair inputKey (pair (lit 0) (pair subject (pair normal fuels)))

/-- Check the complete accepted type and the normalization status before
emitting the original request, zero tag and both uncontextualized terms. -/
def assemble : Scalar :=
  dispatch testClaim (lit 0) (dispatch testNormal (lit 0) emit)

def packet (raw header subject replays : Nat) :=
  Nat.pair (Nat.pair raw header) (Nat.pair subject replays)

theorem assembled (Γ : List Ty) (a : Ty) (t : Term) (e : Evidence) :
    Scalar.value assemble (packet (encode Γ a) (width Γ) (bitCode (encodeInput Γ t))
      (Nat.pair
        (Nat.pair e.checkingFuel (packRun (.ok (true, encodeResult (.accepted a)))))
        (Nat.pair e.evaluationFuel (packRun (.ok (true, encodeInput Γ e.normal)))))) =
      TypedSKProofWire.encode Γ a t e := by
  simp only [assemble, dispatch_value, testClaim, testNormal, emit, packet, inputKey, inputWidth,
    frame, results, check, normalize, pair, comp, fst, snd, lit, Nat.unpair_pair, next_exact,
    packRun, TypedSKValueCodec.packRunFrame, TypedSKValueCodec.runFields, equalFlag_value,
    ite_true, eq_self, Nat.one_ne_zero, ite_false, strip_exact]
  rfl

theorem bad_claim (Γ : List Ty) (a : Ty) (n c f other : Nat)
    (h : c ≠ Nat.pair 5 (bitCode (encodeResult (.accepted a)))) :
    Scalar.value assemble (packet (encode Γ a) (width Γ) n (Nat.pair (Nat.pair f c) other)) = 0 := by
  simp only [assemble, dispatch_value, testClaim, packet, inputKey, results, check, pair, comp,
    fst, snd, lit, Nat.unpair_pair, next_exact, equalFlag_value, h, ite_false, ite_true]

theorem bad_normal (Γ : List Ty) (a : Ty) (n c e tag payload : Nat) (h : tag ≠ 5) :
    Scalar.value assemble (packet (encode Γ a) (width Γ) n
      (Nat.pair (Nat.pair c (Nat.pair 5 (bitCode (encodeResult (.accepted a)))))
        (Nat.pair e (Nat.pair tag payload)))) = 0 := by
  simp only [assemble, dispatch_value, testClaim, testNormal, packet, inputKey, results, check, normalize,
    pair, comp, fst, snd, lit, Nat.unpair_pair, next_exact, equalFlag_value, h,
    eq_self, ite_true, Nat.one_ne_zero, ite_false]

def prepared : Code :=
  .pair (.pair .left (.comp (Scalar.code contextWidth) .left)) (.pair .right (.comp both .right))

/-- Two coordinates only. The second is the full annotated input frame
of the recovered term, with the original ordered context. -/
def producer : Code := .comp (Scalar.code assemble) prepared

theorem exact_positive (Γ : List Ty) (a : Ty) (t : Term) (e : Evidence)
    (found : extract Γ a = some (t,e)) :
    producer.eval (Nat.pair (encode Γ a) (bitCode (encodeInput Γ t))) =
      Part.some (TypedSKProofWire.encode Γ a t e) := by
  simp only [producer, prepared, Roadmap45.EvalLaws.composition, Roadmap45.EvalLaws.pairing, Roadmap45.EvalLaws.firstProjection, Roadmap45.EvalLaws.secondProjection,
    Nat.unpair_pair, Scalar.correct, context_width, extract_replay Γ a t e found,
    Part.bind_some, Part.map_some]
  exact congrArg Part.some (assembled Γ a t e)

theorem exact_positive_decode (Γ : List Ty) (a : Ty) (t : Term) (e : Evidence)
    (found : extract Γ a = some (t,e)) :
    ∃ n, producer.eval (Nat.pair (encode Γ a) (bitCode (encodeInput Γ t))) = Part.some n ∧
      TypedSKProofWire.decode Γ a n = some (t,e) ∧
      TypedSKExecutableAcceptance.accept Γ t a e = .ok () := by
  exact ⟨TypedSKProofWire.encode Γ a t e,exact_positive Γ a t e found,
    (TypedSKProofWire.decode_exact Γ a _ t e).mpr rfl,
    (TypedSKProofEvidence.extract_valid Γ a t e found).1⟩

#print axioms exact_positive
#print axioms exact_positive_decode
end D5.S0.Rewriting.P4PositiveEndpoint
