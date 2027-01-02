import RightWide03
set_option autoImplicit false
namespace D5.S0.Rewriting.P4Radix.Checker
open Nat.Partrec (Code)
open D5.S0.Computability.WordNetwork
open TypedSKValueCodec (packInput)
open private Scalar.code Scalar.value Scalar.correct fst snd arg lit comp pair
  comp_eval pair_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode

private theorem zeroBlock (d : Nat) (f : Nat → Nat) (h : ∀ i, f i = 0) : Digits.block d f = 0 := by
  induction d generalizing f with
  | zero => exact h 0
  | succ d ih =>
    rw [Digits.block, ih f h, ih _ (fun i => h _)]
    rfl

private def enlargeSide := pair fst (pair snd (lit 0))

private theorem side_value (ws : List Word) (h : ws.length ≤ 64) :
    Scalar.value enlargeSide (Digits.pack 6 ws) = Digits.pack 7 ws := by
  have zeros : Digits.block 6 (fun i => Digits.digit ws (2^6+i)) = 0 := by
    apply zeroBlock
    intro i
    unfold Digits.digit
    rw [List.getElem?_eq_none (show ws.length ≤ 2^6+i by omega)]
    rfl
  simp only [enlargeSide, pair, fst, snd, lit, Digits.pack, Nat.unpair_pair]
  rw [show Digits.block 7 (Digits.digit ws) = Nat.pair (Digits.block 6 (Digits.digit ws))
    (Digits.block 6 (fun i => Digits.digit ws (2^6+i))) from rfl, zeros]

private def widen := pair (pair (comp fst fst) (comp enlargeSide (comp snd fst))) (comp enlargeSide snd)
def widenCode : Code := Scalar.code widen

theorem widen_exact (c : Config) (h : Six.fits 6 c.tape) :
    widenCode.eval (Six.start 6 c) = Part.some (Six.start 7 c) := by
  rw [widenCode, Scalar.correct]
  simp only [widen, pair, comp, fst, snd, Six.start, Six.frame, Nat.unpair_pair, side_value _ h.1,
    side_value _ h.2]

/-- For a live 64-cell result whose actual next instruction is opcode 11.
The supplied fuel is passed through the original run, then a real one-step
continuation uses the wider window. -/
def afterRight : Code := .comp (rightCode p 7) (.comp widenCode code)

theorem after_right_exact (bs : TypedSKCodec.Bits) (n : Nat) (h : bs.length ≤ 64)
    (c : Config) (prev : trace p 6 n (TypedSKExecutableAcceptance.checkingTarget.initial bs) = some (.next c))
    (fits : Six.fits 6 c.tape) (q : Fin 4008) (s : Fin 4) (hs : c.tape.scan.val = s.val)
    (hq : c.state.val < 4008) (row : p.rom[c.state.val][s.val] = .move 3 .right q) :
    afterRight.eval (packInput (bs,n)) = Part.some (Six.observe 7 (Six.clip 7 (tick p c))) := by
  rw [afterRight, comp_eval, comp_eval, exact_run bs n h, prev]
  simp only [Six.observe, Part.bind_some, widen_exact c fits]
  have l := fits.1
  have r := fits.2
  exact right_tick p 7 c q (by unfold Six.fits; constructor <;> omega) (by omega) s hs hq row

#print axioms widen_exact
#print axioms after_right_exact
end D5.S0.Rewriting.P4Radix.Checker
