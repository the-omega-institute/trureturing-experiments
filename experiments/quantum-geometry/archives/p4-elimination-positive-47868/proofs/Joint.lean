import Certificate
set_option autoImplicit false
namespace D5.S0.Rewriting.P4Radix.Joint
open Nat.Partrec (Code)
open D5.S0.Computability.WordNetwork
open TypedSKCodec (Bits)
open TypedSKValueCodec (bitCode packInput)
open private comp_eval pair_eval left_eval right_eval from D5.S0.Rewriting.TypedSKRunCode

/-- One object, one input. The right projection is the original fuel. -/
def startWithFuel : Code := .pair (.comp (ImportWord.loader 6) .left) .right
def code : Code := .comp (Six.bounded 6) startWithFuel

theorem exact_run (bs : Bits) (n : Nat) (h : bs.length ≤ 64) :
    code.eval (packInput (bs,n)) =
      Part.some (Six.observe 6 (Six.trace 6 n (initial Six.table bs))) := by
  have fit : Six.fits 6 (initial Six.table bs).tape := by simpa [Six.fits, initial] using h
  simp only [code, startWithFuel, comp_eval, pair_eval, left_eval, right_eval, packInput,
    Nat.unpair_pair, ImportWord.loader_exact 6 bs h, Part.bind_some, Part.map_some,
    Six.bounded_exact 6 n _ fit]

theorem actual_input (bs : Bits) (n : Nat) (h : bs.length ≤ 64) (cap : packInput (bs,n) < 2^4096) :
    startWithFuel.evaln (2^4096) (packInput (bs,n)) =
      some (Nat.pair (Six.start 6 (initial Six.table bs)) n) := by
  let x := packInput (bs,n)
  have loader : (ImportWord.loader 6).evaln (2^4096) x.unpair.1 =
      some (Six.start 6 (initial Six.table bs)) := by
    simp only [x, packInput, Nat.unpair_pair, LoadCheck.bounded_loader bs h]
  have left : Code.evaln (2^4096) (.comp (ImportWord.loader 6) .left) x =
      some (Six.start 6 (initial Six.table bs)) := by
    generalize hk : 2^4096 = k at *
    cases k with
    | zero => omega
    | succ k =>
      have hx : x ≤ k := Nat.lt_succ_iff.mp cap
      simp [Code.evaln, hx, loader]
  generalize hk : 2^4096 = k at *
  cases k with
  | zero => omega
  | succ k =>
    simp only [startWithFuel, Code.evaln.eq_6, Option.bind_eq_bind, Seq.seq, Option.map_eq_map]
    rw [show packInput (bs,n) = x from rfl, left]
    have hx : x ≤ k := Nat.lt_succ_iff.mp cap
    simp [Code.evaln, hx]
    simp only [x, packInput, Nat.unpair_pair]

theorem actual_composition (bs : Bits) (n : Nat) (h : bs.length ≤ 64)
    (cap : packInput (bs,n) < 2^4096) :
    code.evaln (2^4096) (packInput (bs,n)) =
      (Six.bounded 6).evaln (2^4096) (Nat.pair (Six.start 6 (initial Six.table bs)) n) := by
  have front := actual_input bs n h cap
  generalize hk : 2^4096 = k at *
  cases k with
  | zero => omega
  | succ k =>
    simp [code, Code.evaln.eq_7, Nat.lt_succ_iff.mp cap, front]

#print axioms exact_run
#print axioms actual_composition
end D5.S0.Rewriting.P4Radix.Joint
