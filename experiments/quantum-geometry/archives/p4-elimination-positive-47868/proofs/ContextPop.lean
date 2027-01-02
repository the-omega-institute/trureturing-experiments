import ContextArithmetic
import ContextWords
import Batteries.Tactic.OpenPrivate
set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ContextBuild
open Nat.Partrec (Code)
open D5.S0.Rewriting
open P4Radix.LoadCheck
open IndexedWindow.Bounded (enough big dispatchWide)
open private Scalar Scalar.code Scalar.value arg lit fst snd inc comp pair pred
  repeatStep add add_value sub sub_value dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode
open private addSmall from ScanActionCapacity
open private compareAdmissible wideBits from PositiveFrontCapacity
open private lessFlag lessFlag_value from PairBoundaryCode
open private throughPair throughPair_value from PairPredecessor
open private predecessor from ContextArithmetic

theorem chooseBranch {k x : Nat} {p a b : Scalar} (hk : enough k) (hx : B 1024 x)
    (flag : Hit k p x) (small : B 512 (Scalar.value p x))
    (off : Hit k a x ∧ B 512 (Scalar.value a x))
    (on : Hit k b x ∧ B 512 (Scalar.value b x)) :
    Hit k (dispatch p a b) x ∧ B 512 (Scalar.value (dispatch p a b) x) := by
  refine ⟨dispatchWide hk hx flag small (fun _ => off) (fun _ => on), ?_⟩
  rw [dispatch_value]
  split
  · exact off.2
  · exact on.2

private theorem throughHit {k n : Nat} {dec : Scalar}
    (hk : enough k) (hn : B 128 n)
    (smaller : ∀ m, B 128 m → Hit k dec m)
    (value : ∀ m, Scalar.value dec m = m-1) :
    Hit k (throughPair dec) n := by
  obtain ⟨a,b,rfl⟩ : ∃ a b, Nat.pair a b = n := ⟨_,_,Nat.pair_unpair n⟩
  let x := Nat.pair a b
  have full := big hk (grow hn (by decide))
  have aFit : B 128 a := (Nat.left_le_pair _ _).trans_lt hn
  have bFit : B 128 b := (Nat.right_le_pair _ _).trans_lt hn
  let beforeA := comp dec fst
  let beforeB := comp dec snd
  have hx : B 1024 x := grow hn (by decide)
  have l : Hit k fst x ∧ B 128 (Scalar.value fst x) :=
    ⟨f full, by simp only [fst, x, Nat.unpair_pair]; exact aFit⟩
  have r : Hit k snd x ∧ B 128 (Scalar.value snd x) :=
    ⟨s full, by simp only [snd, x, Nat.unpair_pair]; exact bFit⟩
  have preL : Hit k beforeA x ∧ B 128 (Scalar.value beforeA x) := by
    refine ⟨chain l.1 (smaller _ l.2), ?_⟩
    simp only [beforeA, comp, fst, x, Nat.unpair_pair, value]
    exact (Nat.sub_le _ _).trans_lt aFit
  have preR : Hit k beforeB x ∧ B 128 (Scalar.value beforeB x) := by
    refine ⟨chain r.1 (smaller _ r.2), ?_⟩
    simp only [beforeB, comp, snd, x, Nat.unpair_pair, value]
    exact (Nat.sub_le _ _).trans_lt bFit
  have together {y z : Scalar} (h : Hit k y x ∧ B 128 (Scalar.value y x))
      (g : Hit k z x ∧ B 128 (Scalar.value z x)) :
      Hit k (pair y z) x ∧ B 512 (Scalar.value (pair y z) x) :=
    ⟨both h.1 g.1, grow (bound h.2 g.2) (by decide)⟩
  have duplicate : Hit k (comp (pair arg arg) beforeB) x ∧
      B 512 (Scalar.value (comp (pair arg arg) beforeB) x) := by
    have fit := big hk (grow preR.2 (by decide))
    refine ⟨chain preR.1 (both (idHit fit) (idHit fit)), ?_⟩
    simp only [comp, pair, arg, id_eq]
    exact grow (bound preR.2 preR.2) (by decide)
  have zero : Hit k (lit 0) x ∧ B 512 (Scalar.value (lit 0) x) :=
    ⟨constHit full (by unfold enough at hk; omega), by simp [lit, B]⟩
  have left := chooseBranch hk hx l.1 (grow l.2 (by decide)) zero (together preL l)
  have off := chooseBranch hk hx r.1 (grow r.2 (by decide)) left (together l preR)
  have on := chooseBranch hk hx l.1 (grow l.2 (by decide)) duplicate (together preL r)
  exact (chooseBranch hk hx (compareAdmissible hk aFit bFit)
    (by simp only [x, lessFlag_value, B]; split <;> decide) off on).1

theorem fastHit {k x : Nat} (hk : 2^4095 ≤ k) (hx : B 128 x) :
    Hit k P4PairPredecessor.fast x := by
  have enoughK : enough k := by unfold enough; omega
  exact throughHit enoughK hx
    (fun _ fit => throughHit enoughK fit (fun _ inner => predecessor (by omega) inner) (fun _ => rfl))
    (fun n => throughPair_value pred (fun _ => rfl) n)

#print axioms fastHit
end Roadmap45.ContextBuild
