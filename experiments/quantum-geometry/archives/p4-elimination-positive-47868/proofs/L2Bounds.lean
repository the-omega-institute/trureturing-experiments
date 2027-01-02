import L2IndexedInput

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.L2Input

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Rewriting.P4Radix
open TypedSKCodec (Bits)
open TypedSKValueCodec (bitCode packInput)
open TypedSKExecutableAcceptance (normalizingTarget)
open Roadmap45.RandomAccessTape (Window normalizing_initial_layout)
open private bitsValue_bound from D5.S0.Rewriting.TypedSKValueCodec
open private read_place from WindowLoad

private theorem pair_bound {a b m : Nat} (ha : a < m) (hb : b < m) :
    Nat.pair a b < m^2 :=
  (Nat.pair_lt_max_add_one_sq a b).trans_le
    (Nat.pow_le_pow_left (Nat.succ_le_of_lt (max_lt ha hb)) 2)

private theorem block_four (d : Nat) (f : Nat → Nat) (h : ∀ i, f i < 4) :
    Digits.block d f < 2^(2*2^d) := by
  induction d generalizing f with
  | zero => exact h 0
  | succ d ih =>
    rw [Digits.block, Nat.pow_succ 2 d, ← Nat.mul_assoc, pow_mul]
    exact pair_bound (ih f h) (ih _ (fun i => h _))

private theorem initial_cell_four (bs : Bits) (i : Nat) :
    ((Window.place (normalizingTarget.initial bs).tape 256 128).read i).val < 4 := by
  have layout := normalizing_initial_layout bs
  by_cases within : i < 256
  · rw [read_place _ _ _ _ within, layout.1, layout.2]
    by_cases left : i < 128
    · rw [ite_eq_left left]
      cases 128-(i+1) <;> simp
    · rw [ite_eq_right left]
      let l : List Word := 3 :: ((bs.map fun b => if b then 2 else 1) ++ List.replicate 5 3)
      change (l[i-128]?.getD 0).val < 4
      by_cases has : i-128 < l.length
      · rw [List.getElem?_eq_getElem has, Option.getD_some]
        have mem := List.getElem_mem (l := l) has
        simp only [l, List.mem_cons, List.mem_append, List.mem_map, List.mem_replicate] at mem
        rcases mem with eq | ⟨b, _, eq⟩ | ⟨_, eq⟩
        · rw [eq]; decide
        · rw [← eq]; cases b <;> decide
        · rw [eq]; decide
      · rw [List.getElem?_eq_none (by omega)]
        decide
  · have noneAt : (Window.place (normalizingTarget.initial bs).tape 256 128).cells[i]? = none :=
      Array.getElem?_eq_none (by simpa [Window.place] using Nat.le_of_not_gt within)
    rw [Window.read, noneAt]
    decide

theorem frame_bound (bs : Bits) (room : bs.length ≤ 58) :
    let source := normalizingTarget.initial bs
    frame 0 source.state.val (Window.place source.tape 256 128) < 2^1024 := by
  intro source
  let w := Window.place source.tape 256 128
  have dat : data w < 2^512 := block_four 8 _ (initial_cell_four bs)
  have layout := normalizing_initial_layout bs
  have left : w.leftLen = 1 := by
    change source.tape.left.length = 1
    rw [layout.1]
    rfl
  have right : w.rightLen ≤ 64 := by
    change source.tape.right.length ≤ 64
    rw [layout.2]
    simp
    omega
  have lengths : Nat.pair w.leftLen w.rightLen < 2^16 := by
    -- Both initial length fields fit below 128.
    have b : Nat.pair w.leftLen w.rightLen < (2^7)^2 :=
      pair_bound (by omega) (by omega)
    exact b.trans_le (by decide)
  have loc : location w < 2^32 := by
    unfold location
    have b : Nat.pair w.pos (Nat.pair w.leftLen w.rightLen) < (2^16)^2 :=
      pair_bound (by change 128 < 2^16; decide) (lengths)
    convert b using 1
  have tagState : Nat.pair 0 source.state.val < 2^32 := by
    have b : Nat.pair 0 source.state.val < (2^12)^2 :=
      pair_bound (by decide) source.state.isLt
    exact b.trans_le (by decide)
  have header : Nat.pair (Nat.pair 0 source.state.val) (location w) < 2^64 := by
    have b := pair_bound tagState loc
    convert b using 1
  have out : frame 0 source.state.val w < (2^512)^2 :=
    pair_bound (header.trans_le (by decide)) dat
  convert out using 1

theorem input_bound (bs : Bits) (n : Nat) (room : bs.length ≤ 58) (fuel : n < 2^128) :
    packInput (bs,n) < 2^256 := by
  have bits : Lax51Proofs.RamToTM.bitsValue bs < 2^64 :=
    (bitsValue_bound bs).trans_le (Nat.pow_le_pow_right (by decide) (by omega))
  have codeSmall : bitCode bs < (2^64)^2 := pair_bound (by omega) bits
  have result : packInput (bs,n) < (2^128)^2 :=
    pair_bound (show bitCode bs < 2^128 by convert codeSmall using 1) fuel
  convert result using 1

theorem with_fuel_bound (bs : Bits) (n : Nat) (room : bs.length ≤ 58) (fuel : n < 2^128) :
    let source := normalizingTarget.initial bs
    Nat.pair (frame 0 source.state.val (Window.place source.tape 256 128)) n < 2^2048 := by
  intro source
  have out := pair_bound (frame_bound bs room) (fuel.trans_le (show 2^128 ≤ 2^1024 by decide))
  convert out using 1

#print axioms frame_bound
#print axioms input_bound
#print axioms with_fuel_bound

end Roadmap45.IndexedWindow.L2Input
