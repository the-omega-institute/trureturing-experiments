import BoundedMove
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.Bounded

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.P4Radix.LoadCheck
open D5.S0.Rewriting.TypedSKExecutableAcceptance (checkingTarget)
open Roadmap45.RandomAccessTape (Window)
open private headers from BoundedMove
open private route from WideMove03
open private Scalar Scalar.code Scalar.value fst snd lit comp pair choose arg Scalar.correct
  from D5.S0.Rewriting.TypedSKRunCode

private theorem info {k x : Nat} (full : x < k) :
    Hit k (comp snd fst) x ∧ Hit k (comp fst (comp fst fst)) x ∧
    Hit k (comp snd (comp fst fst)) x ∧ Hit k (comp snd lengths) x := by
  have outer := f full
  have first := (Nat.unpair_left_le _).trans_lt full
  have coord := chain outer (s first)
  have stateField := chain outer (f first)
  have st := (Nat.unpair_left_le _).trans_lt first
  have loc := (Nat.unpair_right_le _).trans_lt first
  have rl := (Nat.unpair_right_le _).trans_lt loc
  exact ⟨coord, chain stateField (f st), chain stateField (s st),
    chain (chain coord (s loc)) (s rl)⟩

theorem scanHit {k : Nat} (h : 2^2049 < k) (q : Word) (w : Window)
    (inv : w.Invariant) (size : w.cells.size = 256) (valid : Alphabet w) :
    Hit k scan (frame 0 q.val w) := by
  let x := frame 0 q.val w
  have hx : B 1024 x := frame_bound w inv size valid _ _ (by decide) q.isLt
  have full := big h.le hx
  have r := (info full).2.2.2
  have right : Scalar.value (comp snd lengths) x = w.rightLen := by
    simp only [x, lengths, comp, frame, location, fst, snd, Nat.unpair_pair]
  have fits := inv.1.2
  refine shortcut h hx _ _ r (by rw [right]; unfold B; omega) 0 (by decide) ?_
  intro nonzero
  rw [right] at nonzero
  have pos := (headers full).2
  apply chain (both pos (s full))
  simp only [pair, index, comp, x, frame, location, fst, snd, Nat.unpair_pair]
  exact readHit h.le 8 0 w.pos (by decide) (Nat.zero_le _) (by omega) _ valid

private theorem rowFit (net : Program 4008) (q s : Word) (hq : q.val < 4008) (hs : s.val < 4) :
    ∃ a b, row net q s = Nat.pair a b ∧ Nat.pair a b < 2^24 ∧ b < 16 := by
  simp only [row, dite_eq_left hq, dite_eq_left hs, Program.wordTable, Vector.getElem_map]
  let r := (net.rom[q.val][s.val]).toWords net.fits
  have op : r.2.val < 16 := by
    unfold r
    cases net.rom[q.val][s.val] with
    | halt b => cases b <;> simp [Instruction.toWords]
    | move sym dir dest =>
      have small := sym.isLt
      cases dir <;> simp only [Instruction.toWords, Fin.val_castLE] <;> omega
  have pairSmall : Nat.pair r.1.val r.2.val < 2^24 :=
    bound (p:=12) r.1.isLt (op.trans_le (by decide))
  exact ⟨_,_,rfl,pairSmall,op⟩

def SelectorReady (net : Program 4008) : Prop :=
  ∀ k, 2^4096 - 133425 ≤ k → ∀ q s : Word, q.val < 4008 → s.val < 4 →
    Hit k (selector net) (Nat.pair q.val s.val)

private theorem pairValue (a b : Scalar) (x : Nat) :
    Scalar.value (pair a b) x = Nat.pair (Scalar.value a x) (Scalar.value b x) := rfl

theorem frontHit {k : Nat} (h : 2^4096 - 133425 ≤ k) (ready : SelectorReady checkingTarget.program)
    (q : Word) (w : Window) (hq : q.val < 4008) (inv : w.Invariant) (size : w.cells.size = 256)
    (valid : Alphabet w) :
    Hit k (front checkingTarget.program) (frame 0 q.val w) := by
  let x := frame 0 q.val w
  have hx : B 1024 x := frame_bound w inv size valid _ _ (by decide) q.isLt
  have enough : 2^2049 < k := by omega
  have head := info (big enough.le hx)
  have scanBound : w.scan.val < 4 := by
    unfold Window.scan
    split
    · decide
    · exact valid _
  have key : Hit k (pair state scan) x := both head.2.2.1 (scanHit enough q w inv size valid)
  have pairResult : Scalar.value (pair state scan) x = Nat.pair q.val w.scan.val := by
    rw [pairValue]
    unfold x

    rw [scan_exact q.val w inv size]
    simp only [state, comp, fst, snd, frame, Nat.unpair_pair]
  have instruction : Hit k (command checkingTarget.program) x := by
    apply chain key
    rw [pairResult]
    exact ready k h q w.scan hq scanBound
  exact both (both instruction head.1) (s (big enough.le hx))

private theorem runActive {k x : Nat} (h : 2^2049 < k) (hx : B 1024 x) (a : Scalar)
    (t : Hit (k-1) tag x) (current : Scalar.value tag x = 0) (act : Hit (k-1) a x) :
    Hit k (route tag a arg) x :=
  routeHit h hx t (by rw [current]; unfold B; decide) (fun _ => act) (fun bad => (bad current).elim)

private theorem boundedResult {k x y : Nat} (code : Scalar) (value : Hit k code x)
    (semantic : (Scalar.code code).eval x = Part.some y) : (Scalar.code code).evaln k x = some y := by
  rw [Scalar.correct, Part.some_inj] at semantic
  rw [← semantic]
  exact value

theorem stepHit {k : Nat} (h : 2^4096 - 133425 < k) (ready : SelectorReady checkingTarget.program)
    (q : Word) (w : Window) (hq : q.val < 4008) (inv : w.Invariant) (size : w.cells.size = 256)
    (valid : Alphabet w) :
    (step checkingTarget.program).evaln k (frame 0 q.val w) =
      some (encode (RandomAccessTape.tick checkingTarget.program q w)) := by
  let x := frame 0 q.val w
  have hx : B 1024 x := frame_bound w inv size valid _ _ (by decide) q.isLt
  have enough : 2^2049 < k := by omega
  have t : Hit (k-1) tag x := (info (big (k:=k-1) (by unfold Bounded.enough; omega) hx)).2.1
  have current : Scalar.value tag x = 0 := by
    simp only [x, tag, comp, fst, frame, Nat.unpair_pair]
  have frontResult := frontHit (k:=k-1) (by omega) ready q w hq inv size valid
  have scanBound : w.scan.val < 4 := by
    unfold Window.scan
    split
    · decide
    · exact valid _
  have act : Hit (k-1) (comp execute (front checkingTarget.program)) x := by
    apply chain frontResult

    rw [front_exact _ _ _ inv size]
    obtain ⟨a,b,r,small,inside⟩ := rowFit checkingTarget.program q w.scan hq scanBound
    rw [r]
    exact executeHit (by omega) a b small w inv size valid inside
  exact boundedResult (advance checkingTarget.program) (runActive enough hx _ t current act)
    (step_exact checkingTarget.program q w inv size)

#print axioms frontHit
#print axioms stepHit
end Roadmap45.IndexedWindow.Bounded
