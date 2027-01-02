import AddBound
set_option autoImplicit false
set_option exponentiation.threshold 4096
namespace D5.S0.Rewriting.P4Radix.LoadCheck
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc comp pair
  from D5.S0.Rewriting.TypedSKRunCode
open private slide slide_value from Digits
open private pull drop_value from Window

private theorem digitB (d : Nat) (h : d ≤ 6) (f : Nat → Nat) (hf : ∀ i, f i ≤ 1) :
    B 64 (Digits.block d f) := by
  have b := blockB d 1 f (fun j => small (by decide) (hf j))
  exact grow b (by rw [one_mul]; exact Nat.pow_le_pow_right (by decide) h)

private theorem packedB (d : Nat) (h : d ≤ 6) (f : Nat → Nat) (hf : ∀ i, f i ≤ 1)
    (z : Nat) (hz : z ≤ 1) : B 128 (Nat.pair (Digits.block d f) z) :=
  bound (digitB d h f hf) (b64 (by omega))

private theorem joinHit {x : Nat} (h : x < 2^2050) :
    Hit (2^2050) (pair (pair (comp fst fst) (comp fst snd)) (comp snd snd)) x :=
  both (both (left (f h) (subL h)) (left (s h) (subR h))) (right (s h) (subR h))

theorem slideHit (d : Nat) (h : d ≤ 6) (w : Nat) (hw : w ≤ 1) (g : Nat → Nat) (hg : ∀ i, g i ≤ 1) :
    Hit (2^2050) (slide d) (Nat.pair w (Digits.block d g)) := by
  induction d generalizing w g with
  | zero => exact idHit (grow (bound (b64 (by omega)) (digitB _ h g hg)) (by decide : 128 ≤ 2050))
  | succ d ih =>
    have hd : d ≤ 6 := by omega
    let g' := fun i => g (2^d+i)
    let a := Nat.pair w (Digits.block (d+1) g)
    let x := Nat.pair w (Digits.block d g)
    let lo := comp (slide d) (pair fst (comp fst snd))
    let hi := comp (slide d) (pair (comp snd fst) snd)
    let b := Nat.pair (Scalar.value (slide d) x) (Digits.block d g')
    let carry := g (2^d-1)
    have A : a < 2^2050 := grow (bound (b64 (by omega)) (digitB _ h _ hg)) (by decide : 128 ≤ 2050)
    have low : Hit (2^2050) lo a := by
      apply chain (both (f A) (left (s A) (subR A)))
      simp only [pair, fst, snd, comp, a, Nat.unpair_pair, Digits.block]
      exact ih hd _ hw _ hg
    have loV : Scalar.value lo a = Scalar.value (slide d) x := by
      simp only [lo, a, x, comp, pair, fst, snd, Nat.unpair_pair, Digits.block]
    have loB : B 128 (Scalar.value (slide d) x) := by
      rw [show x = _ from rfl, slide_value]
      exact packedB d hd _ (fun i => by cases i with | zero => exact hw | succ i => exact hg i) _ (hg _)
    have B' : b < 2^2050 := grow (bound loB (grow (digitB _ hd g' (fun i => hg _)) (by decide : 64 ≤ 128)))
      (by decide : 256 ≤ 2050)
    have atB : Scalar.value (pair lo (comp snd snd)) a = b := by
      rw [show Scalar.value (pair lo (comp snd snd)) a = Nat.pair (Scalar.value lo a) (Scalar.value (comp snd snd) a) from rfl, loV]
      simp only [b, a, comp, snd, Nat.unpair_pair, Digits.block, g']
    have high : Hit (2^2050) hi b := by
      apply chain (both (right (f B') (subL B')) (s B'))
      simp only [pair, comp, fst, snd, b, x, Nat.unpair_pair, slide_value]
      exact ih hd _ (hg _) g' (fun i => hg _)
    have hiB : B 128 (Scalar.value hi b) := by
      simp only [hi, pair, comp, fst, snd, b, x, Nat.unpair_pair, slide_value]
      exact packedB d hd _ (fun i => by cases i with | zero => exact hg _ | succ i => exact hg _) _ (hg _)
    apply chain (chain (both low (right (s A) (subR A))) (atB.symm ▸ both (f B') high))
    apply joinHit
    change Scalar.value (pair fst hi) (Scalar.value (pair lo (comp snd snd)) a) < 2^2050
    rw [atB]
    simp only [pair, fst, b, Nat.unpair_pair]
    exact grow (bound loB hiB) (by decide : 256 ≤ 2050)

theorem pullHit (d : Nat) (h : d ≤ 6) (g : Nat → Nat) (hg : ∀ i, g i ≤ 1) :
    Hit (2^2050) (pull d) (Nat.pair (Digits.block d g) (g (2^d))) := by
  induction d generalizing g with
  | zero =>
    have a : Nat.pair (Digits.block 0 g) (g (2^0)) < 2^2050 :=
      grow (packedB _ h _ hg _ (hg _)) (by decide : 128 ≤ 2050)
    apply chain (idHit a)
    exact both (s a) (f a)
  | succ d ih =>
    have hd : d ≤ 6 := by omega
    let g' := fun i => g (2^d+i)
    let a := Nat.pair (Digits.block (d+1) g) (g (2^(d+1)))
    let x := Nat.pair (Digits.block d g') (g' (2^d))
    let hi := comp (pull d) (pair (comp snd fst) snd)
    let lo := comp (pull d) (pair snd (comp snd fst))
    let b := Nat.pair (Scalar.value (pull d) x) (Digits.block d g)
    have A : a < 2^2050 := grow (packedB _ h _ hg _ (hg _)) (by decide : 128 ≤ 2050)
    have hiVal : Scalar.value (pair (comp snd fst) snd) a = x := by
      simp only [pair, comp, fst, snd, a, x, g', Nat.unpair_pair, Digits.block, pow_succ, Nat.mul_two]
    have high : Hit (2^2050) hi a := by
      apply chain (both (right (f A) (subL A)) (s A))
      rw [hiVal]
      exact ih hd g' (fun i => hg _)
    have hiB : B 128 (Scalar.value (pull d) x) := by
      rw [show x = Nat.pair (Digits.block d g') (g' (2^d)) from rfl, drop_value _ _ _ rfl]
      exact packedB _ hd _ (fun i => hg _) _ (hg _)
    have B' : b < 2^2050 := grow (bound hiB (grow (digitB _ hd g hg) (by decide : 64 ≤ 128)))
      (by decide : 256 ≤ 2050)
    have atB : Scalar.value (pair hi (comp fst fst)) a = b := by
      rw [show Scalar.value (pair hi (comp fst fst)) a = Nat.pair (Scalar.value hi a) (Scalar.value (comp fst fst) a) from rfl]
      change Nat.pair (Scalar.value (pull d) (Scalar.value (pair (comp snd fst) snd) a)) (Scalar.value (comp fst fst) a) = b
      rw [hiVal]
      simp only [a, b, comp, fst, Nat.unpair_pair, Digits.block]
    have low : Hit (2^2050) lo b := by
      apply chain (both (s B') (right (f B') (subL B')))
      simp only [pair, comp, fst, snd, b, x, Nat.unpair_pair, drop_value _ _ _ rfl, g', Nat.add_zero]
      exact ih hd g hg
    have loB : B 128 (Scalar.value lo b) := by
      simp only [lo, pair, comp, fst, snd, b, x, Nat.unpair_pair, drop_value _ _ _ rfl, g', Nat.add_zero]
      exact packedB _ hd _ (fun i => hg _) _ (hg _)
    apply chain (chain (both high (left (f A) (subL A))) (atB.symm ▸ both (f B') low))
    have q : Scalar.value (pair fst lo) (Scalar.value (pair hi (comp fst fst)) a) < 2^2050 := by
      rw [atB]
      simp only [pair, fst, b, Nat.unpair_pair]
      exact grow (bound hiB loB) (by decide : 256 ≤ 2050)
    exact both (both (left (s q) (subR q)) (left (f q) (subL q))) (right (s q) (subR q))

#print axioms slideHit
#print axioms pullHit
end D5.S0.Rewriting.P4Radix.LoadCheck
