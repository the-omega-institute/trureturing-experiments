import RandomAccessTape

set_option autoImplicit false

namespace Roadmap45.RandomAccessTape

open D5.S0.Computability.WordNetwork

namespace Window

/-- Install the two original explicit sides at the given absolute head. -/
def place (t : Tape) (capacity head : Nat) : Window :=
  let left := t.left.toArray
  let right := t.right.toArray
  ⟨Array.ofFn (n := capacity) (fun i =>
    if i.val < head then left[head - (i.val+1)]?.getD 0
    else right[i.val-head]?.getD 0), head, t.left.length, t.right.length⟩

private theorem read_place (t : Tape) (capacity head i : Nat) (hi : i < capacity) :
    (place t capacity head).read i =
      if i < head then t.left[head - (i+1)]?.getD 0
      else t.right[i-head]?.getD 0 := by
  simp [read, place, hi]

theorem place_invariant (t : Tape) (capacity head : Nat)
    (leftFits : t.left.length ≤ head) (rightFits : head + t.right.length ≤ capacity) :
    (place t capacity head).Invariant := by
  constructor
  · exact ⟨leftFits, by simpa [place] using rightFits⟩
  · intro i padding
    change i < head - t.left.length ∨ head + t.right.length ≤ i at padding
    by_cases hi : i < capacity
    · rw [read_place _ _ _ _ hi]
      split
      · have outside : t.left[head - (i+1)]? = none :=
          List.getElem?_eq_none_iff.mpr (by omega)
        simp [outside]
      · have outside : t.right[i-head]? = none :=
          List.getElem?_eq_none_iff.mpr (by omega)
        simp [outside]
    · simp [read, place, hi]

theorem place_exact (t : Tape) (capacity head : Nat)
    (leftFits : t.left.length ≤ head) (rightFits : head + t.right.length ≤ capacity) :
    (place t capacity head).toTape = t := by
  cases t with
  | mk l r =>
    change Tape.mk (place ⟨l,r⟩ capacity head).left (place ⟨l,r⟩ capacity head).right =
      Tape.mk l r
    congr 1
    · apply List.ext_getElem (by simp [left, place])
      intro i windowIndex originalIndex
      simp only [left, List.getElem_ofFn, place]
      have before : head - (i+1) < head := by change l.length ≤ head at leftFits; omega
      have within : head - (i+1) < capacity := by
        change head + r.length ≤ capacity at rightFits
        omega
      change (place ⟨l,r⟩ capacity head).read (head - (i+1)) = l[i]
      rw [read_place _ _ _ _ within, ite_eq_left before]
      change l.length ≤ head at leftFits
      rw [show head - (head - (i+1) + 1) = i by omega, List.getElem?_eq_getElem originalIndex]
      rfl
    · apply List.ext_getElem (by simp [right, place])
      intro i windowIndex originalIndex
      simp only [right, List.getElem_ofFn, place]
      have after : ¬ head + i < head := by omega
      have within : head+i < capacity := by
        change head + r.length ≤ capacity at rightFits
        omega
      change (place ⟨l,r⟩ capacity head).read (head+i) = r[i]
      rw [read_place _ _ _ _ within, ite_eq_right after]
      rw [show head+i-head = i by omega, List.getElem?_eq_getElem originalIndex]
      rfl

end Window

theorem valid_step (p : Program 4008) (q : Word) (w : Window) (h : w.Invariant)
    (valid : (Config.mk q w.toTape).Valid 4008) :
    match tick p q w with
    | .next q' w' => (Config.mk q' w'.toTape).Valid 4008
    | .invalid _ => False
    | _ => True := by
  have original := D5.S0.Computability.WordNetwork.tick_valid p ⟨q,w.toTape⟩ valid
  have compared := tick_exact p q w h
  cases ht : tick p q w with
  | next q' w' =>
    simp only [ht, agreeing] at compared
    rw [compared.1] at original
    exact original.1
  | halt => trivial
  | invalid fault =>
    simp only [ht, agreeing] at compared
    simp only [compared] at original
  | outsideWindow => trivial

#print axioms Window.place_exact
#print axioms Window.place_invariant
#print axioms valid_step

end Roadmap45.RandomAccessTape
