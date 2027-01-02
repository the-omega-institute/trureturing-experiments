import IndexedReplay
import WideChain02
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Rewriting.P4Radix
open D5.S0.Rewriting.TypedSKCodec (Bits)
open D5.S0.Rewriting.TypedSKValueCodec (packInput)
open D5.S0.Rewriting.TypedSKExecutableAcceptance (checkingTarget)
open Roadmap45.RandomAccessTape (Window)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit comp pair
  comp_eval pair_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode
open private constant from SharedROM
open private constant_value from SharedROM
open private read_place from WindowLoad

/-- The checker bit loader starts with an empty left side. The 128-cell
right half is preserved; the low half is a block of zeros. -/
def asWindow : Scalar :=
  let top := comp fst fst
  let len := comp fst snd
  let headInfo := pair (constant 128) (pair (lit 0) len)
  pair (pair top headInfo) (pair (lit 0) (comp snd snd))

private theorem blank_block (d : Nat) (f : Nat → Nat) (empty : ∀ i, f i = 0) :
    Digits.block d f = 0 := by
  induction d generalizing f with
  | zero => exact empty 0
  | succ d ih =>
    rw [Digits.block, ih f empty, ih _ (fun i => empty _)]
    rfl

private theorem block_extensional (d : Nat) (f g : Nat → Nat)
    (equal : ∀ i < 2^d, f i = g i) : Digits.block d f = Digits.block d g := by
  induction d generalizing f g with
  | zero => exact equal 0 (by decide)
  | succ d ih =>
    rw [Digits.block, Digits.block, Nat.pair_eq_pair]
    rw [Nat.pow_succ, Nat.mul_two] at equal
    exact ⟨ih _ _ (fun i hi => equal i (by omega)),
      ih _ _ (fun i hi => equal (2^d+i) (by omega))⟩

theorem data_of_input (right : List Word) :
    data (Window.place ⟨[],right⟩ 256 128) = Nat.pair 0 (Digits.block 7 (Digits.digit right)) := by
  let w := Window.place ⟨[],right⟩ 256 128
  have lower : Digits.block 7 (fun i => (w.read i).val) = 0 := by
    have empty : Digits.block 7 (fun _ => 0) = 0 := blank_block 7 _ (fun _ => rfl)
    rw [← empty]
    apply block_extensional
    intro i hi
    have within : i < 256 := by omega
    rw [show w = Window.place ⟨[],right⟩ 256 128 from rfl, read_place _ _ _ _ within]
    simp [show i < 128 by omega]
  unfold data
  rw [Digits.block]
  have upper : Digits.block 7 (fun i => (w.read (2^7+i)).val) = Digits.block 7 (Digits.digit right) := by
    apply block_extensional
    intro i hi
    have within : 2^7+i < 256 := by omega
    rw [show w = Window.place ⟨[],right⟩ 256 128 from rfl, read_place _ _ _ _ within]
    simp [Digits.digit]
  exact congrArg₂ Nat.pair lower upper

def load : Nat.Partrec.Code :=
  .comp (Scalar.code asWindow) Checker.Wide.start

theorem load_exact (bs : Bits) (fuel : Nat) (length : bs.length ≤ 64) :
    let source := checkingTarget.initial bs
    load.eval (packInput (bs,fuel)) =
      Part.some (frame 0 source.state.val (Window.place source.tape 256 128)) := by
  intro source
  have fit : Six.fits 6 (checkingTarget.initial bs).tape := by
    rw [← Checker.start_match]
    simpa [Six.fits, initial] using length
  rw [load, comp_eval, Checker.Wide.start, comp_eval, comp_eval, Joint.startWithFuel, pair_eval,
    comp_eval, left_eval, right_eval]
  simp only [packInput, Nat.unpair_pair, ImportWord.loader_exact 6 bs length, Checker.start_match,
    Part.bind_some, Part.map_some, left_eval, Checker.widen_exact _ fit, Scalar.correct]
  have sourceData : data (Window.place (checkingTarget.initial bs).tape 256 128) =
      Nat.pair 0 (Digits.block 7 (Digits.digit (checkingTarget.initial bs).tape.right)) := data_of_input _
  change _ = Part.some (frame 0 (checkingTarget.initial bs).state.val (Window.place (checkingTarget.initial bs).tape 256 128))
  simp only [asWindow, pair, comp, fst, snd, lit, constant_value, Six.start, Six.frame, Digits.pack,
    Nat.unpair_pair, frame, location]
  rw [sourceData]
  rfl

#print axioms load_exact
end Roadmap45.IndexedWindow
