import IndexedStep
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.L2

open D5.S0.Computability.WordNetwork
open private Scalar Scalar.value fst snd lit comp pair dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode
open private constant constant_value from SharedROM
open private lessFlag lessFlag_value from PairBoundaryCode

private def encodedWord (p : Program 3596) (q : Fin 3596) (s : Fin 4) : Nat :=
  let words := p.wordTable[q.val][s.val]
  Nat.pair words.1.val words.2.val

private def cell (p : Program 3596) (q : Fin 3596) (s : Fin 4) : Scalar :=
  let words := p.rom[q.val][s.val].toWords p.fits
  pair (constant words.1.val) (lit words.2.val)

private def below (coord : Scalar) (threshold : Nat) : Scalar :=
  comp lessFlag (pair coord (constant threshold))

/-- The four leaves index the actual alphabet of the given ROM row. -/
private def symbols (p : Program 3596) (q : Fin 3596) : Scalar :=
  dispatch (below snd 2)
    (dispatch (below snd 3) (cell p q 3) (cell p q 2))
    (dispatch (below snd 1) (cell p q 1) (cell p q 0))

private theorem symbols_exact (p : Program 3596) (q : Fin 3596) (s : Fin 4) :
    Scalar.value (symbols p q) (Nat.pair q.val s.val) = encodedWord p q s := by
  fin_cases s <;> simp [symbols, dispatch_value, below, comp, pair, snd,
    constant_value, lessFlag_value, cell, lit, encodedWord, Program.wordTable, Vector.getElem_map]

/-- Split a nonempty subinterval of the original ROM. The dependent length
premises ensure that every leaf has an original Fin 3596 row index. -/
private def states (p : Program 3596) (base count : Nat)
    (positive : 0 < count) (within : base + count ≤ 3596) : Scalar :=
  if one : count = 1 then
    symbols p ⟨base, by omega⟩
  else
    let left := count / 2
    dispatch (below fst (base + left))
      (states p (base + left) (count-left) (by omega) (by omega))
      (states p base left (by omega) (by omega))
termination_by count
decreasing_by all_goals omega

private theorem states_exact (p : Program 3596) (q : Fin 3596) (s : Fin 4)
    (base count : Nat) (positive : 0 < count) (within : base + count ≤ 3596)
    (low : base ≤ q.val) (high : q.val < base + count) :
    Scalar.value (states p base count positive within) (Nat.pair q.val s.val) =
      encodedWord p q s := by
  induction count using Nat.strong_induction_on generalizing base with
  | h n ih =>
    rw [states]
    by_cases one : n = 1
    · rw [dite_eq_left one]
      have atBase : (⟨base, by omega⟩ : Fin 3596) = q := Fin.ext (by change base = q.val; omega)
      rw [atBase]
      exact symbols_exact p q s
    · rw [dite_eq_right one]
      simp only [dispatch_value, below, comp, pair, fst, constant_value,
        Nat.unpair_pair, lessFlag_value]
      by_cases left : q.val < base + n/2
      · simp only [left, ite_true, one_ne_zero, ite_false]
        exact ih (n/2) (by omega) base (by omega) (by omega) low left
      · simp only [left, ite_false, ite_true]
        exact ih (n-n/2) (by omega) (base+n/2) (by omega) (by omega) (by omega) (by omega)

def lookup (p : Program 3596) : Scalar :=
  states p 0 3596 (by decide) (by decide)

theorem lookup_exact (p : Program 3596) (q : Fin 3596) (s : Fin 4) :
    Scalar.value (lookup p) (Nat.pair q.val s.val) =
      Nat.pair (p.wordTable[q.val][s.val]).1.val (p.wordTable[q.val][s.val]).2.val :=
  states_exact p q s 0 3596 (by decide) (by decide) (Nat.zero_le _) q.isLt

def row (p : Program 3596) (q s : Word) : Nat :=
  if hq : q.val < 3596 then
    if hs : s.val < 4 then
      let words := p.wordTable[q.val][s.val]
      Nat.pair words.1.val words.2.val
    else Nat.pair 0 15
  else Nat.pair 0 14

def selector (p : Program 3596) : Scalar :=
  dispatch (below fst 3596) (lit (Nat.pair 0 14))
    (dispatch (below snd 4) (lit (Nat.pair 0 15)) (lookup p))

theorem selector_exact (p : Program 3596) (q s : Word) :
    Scalar.value (selector p) (Nat.pair q.val s.val) = row p q s := by
  simp only [selector, dispatch_value, below, comp, pair, fst, snd, Nat.unpair_pair,
    lessFlag_value, constant_value, lit, row]
  by_cases hq : q.val < 3596
  · by_cases hs : s.val < 4
    · simp only [hq, hs, dite_true, ite_true, one_ne_zero, ite_false]
      exact lookup_exact p ⟨q.val,hq⟩ ⟨s.val,hs⟩
    · simp [hq, hs]
  · simp [hq]

#print axioms lookup_exact
#print axioms selector_exact

end Roadmap45.IndexedWindow.L2
