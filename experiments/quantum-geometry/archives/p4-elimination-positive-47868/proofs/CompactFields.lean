import Batteries.Tactic.OpenPrivate
import D5.S0.Rewriting.TypedSKRunCode

set_option autoImplicit false
namespace D5.S0.Rewriting.P4CompactFields

open Nat.Partrec (Code)
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit inc fst snd comp pair
  from D5.S0.Rewriting.TypedSKRunCode

/-- The fields use the runtime width. Concatenating a field does not duplicate
the bits of the previous suffix. -/
def packed : Nat → List Nat → Nat
  | _, [] => 0
  | width, a :: rest => a + 2 ^ width * packed width rest

theorem packed_lt (width : Nat) (fields : List Nat) (fit : ∀ a ∈ fields, a < 2 ^ width) :
    packed width fields < 2 ^ (fields.length * width) := by
  induction fields with
  | nil => simp [packed]
  | cons a rest ih =>
    have first := fit a List.mem_cons_self
    have tail := ih (fun b hb => fit b (List.mem_cons_of_mem a hb))
    have bound : (packed width rest + 1) * 2 ^ width ≤ 2 ^ (rest.length * width) * 2 ^ width :=
      Nat.mul_le_mul_right _ (Nat.succ_le_of_lt tail)
    simp only [packed, List.length_cons, Nat.succ_mul, Nat.pow_add, Nat.mul_comm (2 ^ width)] at bound ⊢
    omega

private theorem split (width a rest : Nat) (fit : a < 2 ^ width) :
    (a + 2 ^ width * rest) % (2 ^ width) = a ∧ (a + 2 ^ width * rest) / (2 ^ width) = rest := by
  exact ⟨by simp [Nat.mod_eq_of_lt fit], by
    rw [Nat.mul_comm, Nat.add_mul_div_right _ _ (Nat.two_pow_pos _), Nat.div_eq_of_lt fit, Nat.zero_add]⟩

def unpack (width : Nat) : Nat → Nat → List Nat
  | 0, _ => []
  | n + 1, raw => raw % (2 ^ width) :: unpack width n (raw / (2 ^ width))

theorem unpack_packed (width : Nat) (fields : List Nat) (fit : ∀ a ∈ fields, a < 2 ^ width) :
    unpack width fields.length (packed width fields) = fields := by
  induction fields with
  | nil => rfl
  | cons a rest ih =>
    have parts := split width a (packed width rest) (fit a List.mem_cons_self)
    simp only [List.length_cons, packed, unpack, parts.1, parts.2]
    exact congrArg (a :: ·) (ih (fun b hb => fit b (List.mem_cons_of_mem a hb)))

private def packFields (width : Nat) (fields : List Nat) : Nat :=
  Nat.pair (Nat.pair width fields.length) (packed width fields)

private def unpackFields (wire : Nat) : List Nat :=
  unpack wire.unpair.1.unpair.1 wire.unpair.1.unpair.2 wire.unpair.2

/-- The raw fixed-width payload retains the absolute field count and zero
fields at either end through the unchanged natural-number pairing. -/
theorem counted_wire_roundtrip (width : Nat) (fields : List Nat)
    (fit : ∀ a ∈ fields, a < 2 ^ width) :
    unpackFields (packFields width fields) = fields := by
  simpa only [unpackFields, packFields, Nat.unpair_pair] using unpack_packed width fields fit

#eval unpackFields (packFields 2 [0,3,0,1,0])
#eval unpackFields (packFields 0 [0,0,0])
#eval unpackFields (packFields 8 [])
#print axioms packed_lt
#print axioms counted_wire_roundtrip

end D5.S0.Rewriting.P4CompactFields
