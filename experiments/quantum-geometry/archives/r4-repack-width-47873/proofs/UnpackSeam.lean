import FixedNumericalReadout

set_option autoImplicit false

namespace Roadmap45.R4ReadoutUnpack

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSK (Ty Term)
open TypedSKCodec (Bits encodeInput encodeResult contextTokens termTokens putTokens putToken)
open TypedSKProofAcceptance (Evidence)
open TypedSKValueCodec (bitCode packInput)
open TypedSKSixStateAcceptance (pack unpack Request)
open BiTagSixStateUniversal (readValue)
open Lax51Proofs.RamToTM (bitsValue)

private theorem pair_cap (a b k : Nat) (ha : a.size ≤ k) (hb : b.size ≤ k) :
    (Nat.pair a b).size ≤ 2 * k := by
  apply Nat.size_le.mpr
  have hmax : max a b + 1 ≤ 2 ^ k := by
    have := Nat.size_le.mp ha
    have := Nat.size_le.mp hb
    omega
  calc
    Nat.pair a b < (max a b + 1) ^ 2 := Nat.pair_lt_max_add_one_sq _ _
    _ ≤ (2 ^ k) ^ 2 := Nat.pow_le_pow_left hmax _
    _ = 2 ^ (2 * k) := by rw [← pow_mul, Nat.mul_comm k 2]

private theorem token_append (token : TypedSKCodec.Token) (tail : Bits) :
    putToken token tail = putToken token [] ++ tail := by
  open TypedSKCheckMachine (unary_atom_packet unary_variable_packet) in
  cases token with
  | atom n => simp only [unary_atom_packet, List.cons_append, List.nil_append, List.append_assoc]
  | var n => simp only [unary_variable_packet, List.cons_append, List.nil_append, List.append_assoc]
  | arrow | k | s | app | emptyContext | addAssumption => rfl

private theorem tokens_append (ts us : List TypedSKCodec.Token) :
    putTokens (ts ++ us) = putTokens ts ++ putTokens us := by
  induction ts with
  | nil => rfl
  | cons t ts ih =>
    rw [List.cons_append, putTokens, putTokens, ih, token_append t (putTokens ts ++ putTokens us),
      token_append t (putTokens ts), List.append_assoc]

private theorem suffix_value_le (pre tail : Bits) : bitsValue tail ≤ bitsValue (pre ++ tail) := by
  induction pre with
  | nil => exact Nat.le_refl _
  | cons b pre ih =>
    simp only [List.cons_append, bitsValue, Nat.bit_val]
    omega

private theorem prepend_fit (pre tail : Bits) {w : Nat}
    (hlen : tail.length < 2 ^ w) (hval : bitsValue tail < 2 ^ w) :
    (pre ++ tail).length < 2 ^ (w + pre.length) ∧
      bitsValue (pre ++ tail) < 2 ^ (w + pre.length) := by
  induction pre with
  | nil => simpa only [List.nil_append, List.length_nil, Nat.add_zero] using ⟨hlen, hval⟩
  | cons b pre ih =>
    obtain ⟨h₁, h₂⟩ := ih
    have positive := Nat.two_pow_pos (w + pre.length)
    simp only [List.cons_append, List.length_cons, bitsValue, Nat.bit_val, ← Nat.add_assoc,
      Nat.pow_succ]
    cases b <;> simp only [Bool.toNat_true, Bool.toNat_false] <;> omega

private theorem contextual_width (Γ : List Ty) (term : Term) (wireWidth : Nat)
    (bare : (bitCode (encodeInput [] term)).size ≤ wireWidth) :
    (bitCode (encodeInput Γ term)).size ≤
      2 * (wireWidth + (putTokens (contextTokens Γ)).length) := by
  let tail := putTokens (termTokens term)
  have bare_frame : encodeInput [] term = putTokens (contextTokens []) ++ tail :=
    tokens_append _ _
  have contextual_frame : encodeInput Γ term = putTokens (contextTokens Γ) ++ tail :=
    tokens_append _ _
  have cap := Nat.size_le.mp bare
  rw [bitCode, bare_frame] at cap
  have len := Nat.lt_of_le_of_lt (Nat.left_le_pair _ _) cap
  have value := Nat.lt_of_le_of_lt (Nat.right_le_pair _ _) cap
  have tailLen : tail.length < 2 ^ wireWidth := by
    simp only [List.length_append] at len
    omega
  have tailValue := Nat.lt_of_le_of_lt (suffix_value_le (putTokens (contextTokens [])) tail) value
  obtain ⟨l, v⟩ := prepend_fit (putTokens (contextTokens Γ)) tail tailLen tailValue
  rw [bitCode, contextual_frame]
  exact pair_cap _ _ _ (Nat.size_le.mpr l) (Nat.size_le.mpr v)

private theorem fields_of_wire (Γ : List Ty) (a : Ty) (wire : Nat)
    (t : Term) (e : Evidence) (decoded : TypedSKProofWire.decode Γ a wire = some (t,e)) :
    (bitCode (encodeInput [] t)).size ≤ wire.size ∧
      (bitCode (encodeInput [] e.normal)).size ≤ wire.size ∧
      e.checkingFuel.size ≤ wire.size ∧ e.evaluationFuel.size ≤ wire.size := by
  have enc := (TypedSKProofWire.decode_exact Γ a wire t e).mp decoded
  let goals := TypedSKGoalCodec.encode Γ a
  let subject := bitCode (encodeInput [] t)
  let normal := bitCode (encodeInput [] e.normal)
  let fuels := Nat.pair e.checkingFuel e.evaluationFuel
  let body := Nat.pair subject (Nat.pair normal fuels)
  change wire = Nat.pair goals (Nat.pair 0 body) at enc
  have body_le : body ≤ wire := by
    rw [enc]
    exact (Nat.right_le_pair 0 body).trans (Nat.right_le_pair goals _)
  have inner : Nat.pair normal fuels ≤ wire := (Nat.right_le_pair subject _).trans body_le
  have fuel_le : fuels ≤ wire := (Nat.right_le_pair normal _).trans inner
  exact ⟨Nat.size_le_size ((Nat.left_le_pair subject _).trans body_le),
    Nat.size_le_size ((Nat.left_le_pair normal _).trans inner),
    Nat.size_le_size ((Nat.left_le_pair _ _).trans fuel_le),
    Nat.size_le_size ((Nat.right_le_pair _ _).trans fuel_le)⟩

private theorem decoded_pack_width (Γ : List Ty) (a : Ty) (wire : Nat)
    (t : Term) (e : Evidence) (decoded : TypedSKProofWire.decode Γ a wire = some (t,e)) :
    (pack (TypedSKProofWireBounds.request Γ a (t,e))).size ≤
      8 * max (2 * (wire.size + (putTokens (contextTokens Γ)).length))
        (bitCode (encodeResult (.accepted a))).size := by
  obtain ⟨ts, ns, cf, ef⟩ := fields_of_wire Γ a wire t e decoded
  let C := (putTokens (contextTokens Γ)).length
  let k := max (2 * (wire.size + C)) (bitCode (encodeResult (.accepted a))).size
  have context : 2 * (wire.size + C) ≤ k := Nat.le_max_left _ _
  have prior : wire.size ≤ k := by omega
  have subject : (bitCode (encodeInput Γ t)).size ≤ k :=
    (contextual_width Γ t wire.size ts).trans context
  have normal : (bitCode (encodeInput Γ e.normal)).size ≤ k :=
    (contextual_width Γ e.normal wire.size ns).trans context
  have ty : (bitCode (encodeResult (.accepted a))).size ≤ k := Nat.le_max_right _ _
  have checks := pair_cap _ _ k subject (cf.trans prior)
  have claims := pair_cap _ _ k ty normal
  have both := pair_cap _ _ (2 * k)
    (show e.evaluationFuel.size ≤ 2 * k from by have := ef.trans prior; omega) claims
  have result := pair_cap _ _ (4 * k)
    (show (Nat.pair (bitCode (encodeInput Γ t)) e.checkingFuel).size ≤ 4 * k from by omega)
    (Nat.le_trans both (by omega))
  simpa only [pack, packInput, TypedSKProofWireBounds.request, k, C, ← Nat.mul_assoc,
    show 2 * 4 = 8 from rfl] using result

/-- The integer passed to the original verifier comes from this terminal tape
and stays within the bit budget of the wire and the original typed request. -/
theorem terminal_request_width (Γ : List Ty) (a : Ty) (s : Tape) (wire n : Nat) (r : Request)
    (read : readValue s = some wire)
    (handoff : Roadmap45.Discovery.originalRead Γ a s = some n)
    (parsed : unpack n = some r) :
    n = pack r ∧ wire.size + 2 ≤ s.right.length ∧
    n.size ≤ 8 * max (2 * (wire.size + (putTokens (contextTokens Γ)).length))
        (bitCode (encodeResult (.accepted a))).size := by
  have goal := (TypedSKGoalCodec.decode_exact (TypedSKGoalCodec.encode Γ a) Γ a).mpr rfl
  simp only [Roadmap45.Discovery.originalRead, read, Option.bind_some, goal,
    Option.map_eq_some_iff] at handoff
  obtain ⟨⟨t,e⟩, decoded, same⟩ := handoff
  have wireBound := decoded_pack_width Γ a wire t e decoded
  obtain ⟨tag, letters, cfg, native, wordRead, haltRead, ringRead, _, _, width⟩ :=
    Roadmap45.ReadoutWork.readValue_allowance s wire read
  have ringLength := Roadmap45.ReadoutWork.clockwise_cells cfg native ringRead
  rw [Roadmap45.ReadoutWork.halt_ring_exact tag letters cfg haltRead] at ringLength
  have letterBound :=
    Roadmap45.ReadoutWork.decodeWords_length_le _ _ _ _ _ wordRead
  refine ⟨(TypedSKSixStateAcceptance.request_exact n r).mp parsed, by omega, ?_⟩
  rw [← same]
  exact wireBound

open Roadmap45.SharedApplicationP1

theorem fixed_terminal_request : ∃ w s, Roadmap45.Discovery.fullRun Roadmap45.Discovery.positive raw w s ∧
    readValue s = some wire ∧ Roadmap45.Discovery.originalRead Γ A s = some packed ∧
    unpack packed = some claim ∧ raw.size = 148 ∧ wire.size = 545 ∧ packed.size = 790 ∧
    wire.size + 2 ≤ s.right.length ∧
    packed.size ≤ 8 * max (2 * (wire.size + (putTokens (contextTokens Γ)).length))
      (bitCode (encodeResult (.accepted A))).size := by
  obtain ⟨w,s,v,run,_,read,loaded,linked,_⟩ := fixed_cost
  rw [loaded, Option.bind_some] at linked
  have bound := terminal_request_width Γ A s wire packed claim read loaded linked
  exact ⟨w,s,run,read,loaded,linked,widths.1,widths.2.1,widths.2.2,bound.2⟩

#print axioms terminal_request_width
#print axioms fixed_terminal_request

end Roadmap45.R4ReadoutUnpack
