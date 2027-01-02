import Mathlib.Computability.PartrecCode

set_option autoImplicit false
namespace Roadmap45.EvalLaws
open Nat.Partrec (Code)

theorem composition (a b : Code) (n : Nat) :
    (Code.comp a b).eval n = (b.eval n).bind (fun x => a.eval x) := rfl

theorem pairing (a b : Code) (n : Nat) :
    (Code.pair a b).eval n = (a.eval n).bind (fun x => (b.eval n).map (Nat.pair x)) := by
  simp only [Code.eval.eq_5, Seq.seq, Part.map_eq_map, Part.bind_map]

theorem firstProjection (n : Nat) : Code.left.eval n = Part.some n.unpair.1 := rfl

theorem secondProjection (n : Nat) : Code.right.eval n = Part.some n.unpair.2 := rfl

theorem zeroValue (n : Nat) : Code.zero.eval n = Part.some 0 := rfl

end Roadmap45.EvalLaws
