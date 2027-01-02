import L2IndexedROM
import BoundedDigit

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.L2

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.P4Radix.LoadCheck
open D5.S0.Rewriting.TypedSKExecutableAcceptance (normalizingTarget)
open Roadmap45.IndexedWindow.Bounded (enough big fixed cutoff dispatchWide)
open private Scalar Scalar.code Scalar.value fst snd lit pair comp dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode
open private constant constant_value from SharedROM
open private leftOf from IndexedTapeBlock
open private cell below symbols states from L2IndexedROM

private def NarrowHit (k : Nat) (code : Scalar) (x : Nat) : Prop :=
  Hit k code x ∧ B 512 (Scalar.value code x)

private theorem branchAt {k x : Nat} (h : enough k) (hx : B 1024 x)
    (coord : Scalar) (project : Hit k coord x) (mid : Nat)
    (indexSmall : Scalar.value coord x < 2^24) (midSmall : mid < 2^24)
    (ge lt : Scalar)
    (onGe : mid ≤ Scalar.value coord x → NarrowHit k ge x)
    (onLt : Scalar.value coord x < mid → NarrowHit k lt x) :
    NarrowHit k (dispatch (below coord mid) ge lt) x := by
  have same : below coord mid = leftOf coord mid := rfl
  obtain ⟨test, flag⟩ := cutoff h hx coord project mid indexSmall midSmall
  rw [← same] at test flag
  have bitBound : B 512 (Scalar.value (below coord mid) x) := by
    rw [flag]
    unfold B
    split <;> decide
  refine ⟨dispatchWide h hx test bitBound (fun zero => onGe ?_)
    (fun one => onLt ?_), ?_⟩
  · rw [flag] at zero
    split at zero <;> omega
  · rw [flag] at one
    split at one <;> omega
  · rw [dispatch_value, flag]
    by_cases inside : Scalar.value coord x < mid
    · simp only [inside, ite_true, Nat.one_ne_zero, ite_false]
      exact (onLt inside).2
    · simp only [inside, ite_false, ite_true]
      exact (onGe (Nat.le_of_not_gt inside)).2

private theorem literalHit {k x n : Nat} (h : enough k) (hx : B 1024 x)
    (hn : B 512 n) : NarrowHit k (lit n) x :=
  ⟨constHit (big h hx) (big h (grow hn (by decide))), hn⟩

private theorem cellHit {k x : Nat} (h : enough k) (hx : B 1024 x)
    (p : Program 3596) (q : Fin 3596) (s : Fin 4) : NarrowHit k (cell p q s) x := by
  let words := p.rom[q.val][s.val].toWords p.fits
  change NarrowHit k (pair (constant words.1.val) (lit words.2.val)) x
  have first : B 12 words.1.val := words.1.isLt
  have second : B 12 words.2.val := words.2.isLt
  refine ⟨both (fixed h hx (grow first (by decide)))
    (literalHit h hx (grow second (by decide))).1, ?_⟩
  simp only [pair, constant_value, lit]
  exact grow (bound first second) (by decide)

private theorem wordKey {q s : Word} : B 24 (Nat.pair q.val s.val) :=
  bound (p:=12) q.isLt s.isLt

private theorem finKey (q : Fin 3596) (s : Fin 4) : B 1024 (Nat.pair q.val s.val) :=
  grow (bound (p:=12) (q.isLt.trans_le (by decide)) (s.isLt.trans_le (by decide))) (by decide)

private theorem symbolsHit {k : Nat} (h : enough k) (p : Program 3596)
    (q : Fin 3596) (s : Fin 4) : NarrowHit k (symbols p q) (Nat.pair q.val s.val) := by
  let x := Nat.pair q.val s.val
  have hx : B 1024 x := finKey q s
  have value : Scalar.value snd x = s.val := by simp only [x, snd, Nat.unpair_pair]
  have proj := D5.S0.Rewriting.P4Radix.LoadCheck.s (big h hx)
  have sliced (mid : Nat) (small : mid < 2^24) (ge lt : Scalar)
      (a : mid ≤ s.val → NarrowHit k ge x) (b : s.val < mid → NarrowHit k lt x) :
      NarrowHit k (dispatch (below snd mid) ge lt) x := by
    apply branchAt h hx snd proj mid (by rw [value]; exact s.isLt.trans_le (by decide)) small ge lt
    · simpa only [value] using a
    · simpa only [value] using b
  change NarrowHit k (symbols p q) x
  rw [symbols]
  apply sliced 2 (by decide)
  · intro upper
    apply sliced 3 (by decide)
    · intro three
      have eq : (3 : Fin 4) = s := Fin.ext (by change 3 = s.val; omega)
      rw [eq]
      exact cellHit h hx p q s
    · intro belowThree
      have eq : (2 : Fin 4) = s := Fin.ext (by change 2 = s.val; omega)
      rw [eq]
      exact cellHit h hx p q s
  · intro lower
    apply sliced 1 (by decide)
    · intro one
      have eq : (1 : Fin 4) = s := Fin.ext (by change 1 = s.val; omega)
      rw [eq]
      exact cellHit h hx p q s
    · intro belowOne
      have eq : (0 : Fin 4) = s := Fin.ext (by change 0 = s.val; omega)
      rw [eq]
      exact cellHit h hx p q s

private theorem statesHit {k : Nat} (h : enough k) (p : Program 3596)
    (q : Fin 3596) (s : Fin 4) (base count : Nat)
    (positive : 0 < count) (within : base+count ≤ 3596)
    (low : base ≤ q.val) (high : q.val < base+count) :
    NarrowHit k (states p base count positive within) (Nat.pair q.val s.val) := by
  let x := Nat.pair q.val s.val
  have hx : B 1024 x := finKey q s
  have value : Scalar.value fst x = q.val := by simp only [x, fst, Nat.unpair_pair]
  have indexSmall : Scalar.value fst x < 2^24 := by
    rw [value]
    exact q.isLt.trans_le (by decide)
  change NarrowHit k (states p base count positive within) x
  induction count using Nat.strong_induction_on generalizing base with
  | h n ih =>
    rw [states]
    by_cases one : n = 1
    · rw [dite_eq_left one]
      have atBase : (⟨base, by omega⟩ : Fin 3596) = q :=
        Fin.ext (by change base = q.val; omega)
      rw [atBase]
      exact symbolsHit h p q s
    · rw [dite_eq_right one]
      apply branchAt h hx fst (D5.S0.Rewriting.P4Radix.LoadCheck.f (big h hx)) (base+n/2) indexSmall (by omega)
      · intro right
        rw [value] at right
        exact ih (n-n/2) (by omega) (base+n/2) (by omega) (by omega) right (by omega)
      · intro left
        rw [value] at left
        exact ih (n/2) (by omega) base (by omega) (by omega) low left

theorem lookupHit {k : Nat} (h : enough k) (p : Program 3596) (q : Fin 3596) (s : Fin 4) :
    Hit k (lookup p) (Nat.pair q.val s.val) := by
  exact (statesHit h p q s 0 3596 (by decide) (by decide) (Nat.zero_le _) q.isLt).1

private theorem selectorNarrow {k : Nat} (h : enough k) (p : Program 3596) (q s : Word) :
    NarrowHit k (selector p) (Nat.pair q.val s.val) := by
  let x := Nat.pair q.val s.val
  have hx : B 1024 x := grow (wordKey (q:=q) (s:=s)) (by decide)
  have stateValue : Scalar.value fst x = q.val := by simp only [x, fst, Nat.unpair_pair]
  have symValue : Scalar.value snd x = s.val := by simp only [x, snd, Nat.unpair_pair]
  have qSmall : Scalar.value fst x < 2^24 := by
    rw [stateValue]
    exact q.isLt.trans_le (by decide)
  have sSmall : Scalar.value snd x < 2^24 := by
    rw [symValue]
    exact s.isLt.trans_le (by decide)
  change NarrowHit k (selector p) x
  rw [selector]
  apply branchAt h hx fst (D5.S0.Rewriting.P4Radix.LoadCheck.f (big h hx)) 3596 qSmall (by decide)
  · intro badState
    exact literalHit h hx (by unfold B; decide)
  · intro stateOk
    rw [stateValue] at stateOk
    apply branchAt h hx snd (D5.S0.Rewriting.P4Radix.LoadCheck.s (big h hx)) 4 sSmall (by decide)
    · intro badSymbol
      exact literalHit h hx (by unfold B; decide)
    · intro symOk
      rw [symValue] at symOk
      exact statesHit h p ⟨q.val,stateOk⟩ ⟨s.val,symOk⟩ 0 3596
        (by decide) (by decide) (Nat.zero_le _) stateOk

/-- All raw Word pairs, including both faults in the source priority order. -/
theorem selectorHit {k : Nat} (h : enough k) (p : Program 3596) (q s : Word) :
    Hit k (selector p) (Nat.pair q.val s.val) :=
  (selectorNarrow h p q s).1

theorem selectorValueBound (p : Program 3596) (q s : Word) :
    B 24 (Scalar.value (selector p) (Nat.pair q.val s.val)) := by
  rw [selector_exact, row]
  by_cases hq : q.val < 3596
  · rw [dite_eq_left hq]
    by_cases hs : s.val < 4
    · rw [dite_eq_left hs]
      exact bound (p:=12) (p.wordTable[q.val][s.val]).1.isLt (p.wordTable[q.val][s.val]).2.isLt
    · rw [dite_eq_right hs]
      unfold B
      decide
  · rw [dite_eq_right hq]
    unfold B
    decide

theorem l2SelectorEvaln (k : Nat) (margin : 2^4096-133425 ≤ k) (q s : Word) :
    (Scalar.code (selector normalizingTarget.program)).evaln k (Nat.pair q.val s.val) =
      some (row normalizingTarget.program q s) := by
  have h : enough k := (show 2^2049 ≤ 2^4096-133425 by decide +kernel).trans margin
  have hit := selectorHit h normalizingTarget.program q s
  rw [Hit, selector_exact] at hit
  exact hit

theorem l2SelectorROM (k : Nat) (margin : 2^4096-133425 ≤ k)
    (q s : Word) (hq : q.val < 3596) (hs : s.val < 4) :
    (Scalar.code (selector normalizingTarget.program)).evaln k (Nat.pair q.val s.val) =
      some (Nat.pair (normalizingTarget.program.wordTable[q.val][s.val]).1.val
                    (normalizingTarget.program.wordTable[q.val][s.val]).2.val) := by
  rw [l2SelectorEvaln k margin q s, row, dite_eq_left hq, dite_eq_left hs]

theorem l2SelectorStateFault (k : Nat) (margin : 2^4096-133425 ≤ k)
    (q s : Word) (hq : ¬ q.val < 3596) :
    (Scalar.code (selector normalizingTarget.program)).evaln k (Nat.pair q.val s.val) =
      some (Nat.pair 0 14) := by
  rw [l2SelectorEvaln k margin q s, row, dite_eq_right hq]

theorem l2SelectorSymbolFault (k : Nat) (margin : 2^4096-133425 ≤ k)
    (q s : Word) (hq : q.val < 3596) (hs : ¬ s.val < 4) :
    (Scalar.code (selector normalizingTarget.program)).evaln k (Nat.pair q.val s.val) =
      some (Nat.pair 0 15) := by
  rw [l2SelectorEvaln k margin q s, row, dite_eq_left hq, dite_eq_right hs]

#print axioms lookupHit
#print axioms selectorHit
#print axioms selectorValueBound
#print axioms l2SelectorROM
#print axioms l2SelectorStateFault
#print axioms l2SelectorSymbolFault

end Roadmap45.IndexedWindow.L2
