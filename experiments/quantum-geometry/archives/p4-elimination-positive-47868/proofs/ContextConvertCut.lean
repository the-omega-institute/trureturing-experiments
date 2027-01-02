import ConvertBound
import Batteries.Tactic.OpenPrivate
set_option autoImplicit false
set_option exponentiation.threshold 4096
namespace Roadmap45.ContextBuild
open D5.S0.Rewriting.P4Radix D5.S0.Rewriting.P4Radix.LoadCheck

open ImportWord (word bit plus plus_value trim split_word limit_succ product product_value zero convert convert_value)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc comp pair
  repeatStep dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value from PairBoundaryCode
open private shell shell_value extend extend_word merge merge_value from Convert01


open private cycle product_loop from Product
theorem productBelow (d x y : Nat) (h : d ≤ 6) (hy : y < ImportWord.limit d) :
    Hit (2^4095) (product d) (Nat.pair (word d x) (word d y)) := by
  let input := Nat.pair (word d x) (word d y)
  let a := Nat.pair input 0
  have b : B 128 input := bound (bitsB _ h _) (bitsB _ h _)
  have ab : B 256 a := bound b (b0 _)
  have X : input < 2^4095 := grow b (by decide)
  have count : 2^d ≤ 64 := Nat.pow_le_pow_right (by decide) h
  have pre := both (both (idHit X) (constHit X (n:=0) (by decide))) (constHit X (n:=2^d) (by omega))
  have run : Hit (2^4095) (repeatStep (cycle d)) (Nat.pair a (2^d)) := by
    apply loopHit _ _ _ (2^2050) _ ab count (by decide) (by omega)
    · intro j _
      rw [show a = _ from rfl, product_loop d x y j hy]
      exact cycleHit _ _ _ _ h ((Nat.div_le_self y (2^j)).trans_lt hy)
    · intro j _
      rw [show a = _ from rfl, product_loop d x y j hy]
      exact bound (bound (bitsB _ h _) (bitsB _ h _)) (grow (bitsB _ h _) (by decide : 64 ≤ 128))
  apply chain (chain pre run)
  apply s
  simp only [comp, pair, arg, lit, id_eq, repeatStep, Nat.unpair_pair, input]
  rw [product_loop d x y _ hy]
  exact grow (bound (bound (bitsB _ h _) (bitsB _ h _)) (grow (bitsB _ h _) (by decide : 64 ≤ 128))) (by decide : 256 ≤ 4095)

private theorem shellHit (d a b : Nat) (hd : d+1 ≤ 6) (ha : a < ImportWord.limit d)
    (hb : b < ImportWord.limit d) :
    Hit (2^4095) (shell d) (Nat.pair (Nat.pair a b) (Nat.pair (word d a) (word d b))) := by
  let n := Nat.pair (Nat.pair a b) (Nat.pair (word d a) (word d b))
  let A := comp extend (comp fst snd)
  let B' := comp extend (comp snd snd)
  have h : d ≤ 6 := by omega
  have aB : B 64 a := grow ha (Nat.pow_le_pow_right (by decide) h)
  have bB : B 64 b := grow hb (Nat.pow_le_pow_right (by decide) h)
  have nB : B 256 n := bound (bound aB bB) (bound (bitsB _ h _) (bitsB _ h _))
  have X : n < 2^4095 := grow nB (by decide)
  have aH : Hit (2^4095) A n := by
    apply chain (left (s X) (subR X))
    have lt := subL (subR X)
    exact both (idHit lt) (constHit lt (by decide))
  have bH : Hit (2^4095) B' n := by
    apply chain (right (s X) (subR X))
    have lt := subR (subR X)
    exact both (idHit lt) (constHit lt (by decide))
  have Aeq : Scalar.value A n = word (d+1) a := by
    simp only [A, comp, extend, fst, snd, arg, id_eq, pair, lit, n, Nat.unpair_pair, extend_word d a ha]
  have Beq : Scalar.value B' n = word (d+1) b := by
    simp only [B', comp, extend, snd, arg, id_eq, pair, lit, n, Nat.unpair_pair, extend_word d b hb]
  have AC : Scalar.value (pair A B') n = Nat.pair (word (d+1) a) (word (d+1) b) := by
    simp only [pair, Aeq, Beq]
  have abH : Hit (2^4095) (comp (plus (d+1)) (pair A B')) n := chain (both aH bH) (by rw [AC]; exact widen (plusHit _ _ _ hd) (by decide))
  have flag : Hit (2^4095) (comp lessFlag fst) n := by
    apply chain (f X)
    simp only [fst, n, Nat.unpair_pair]
    exact lessHit (by decide) aB bB
  change Hit (2^4095) (dispatch (comp lessFlag fst) (pair A (comp (plus (d+1)) (pair A B'))) (pair B' A)) n
  apply dispatchHit (by decide) (grow nB (by decide)) flag
  · simp only [comp, fst, n, Nat.unpair_pair, lessFlag_value]
    apply small (by decide)
    split_ifs <;> decide
  · intro _
    refine ⟨both aH abH, ?_⟩
    rw [pairV, compV (plus (d+1)), Aeq, AC, plus_value]
    exact grow (bound (bitsB _ hd _) (bitsB _ hd _)) (by decide : 128 ≤ 512)
  · intro _
    refine ⟨both bH aH, ?_⟩
    rw [pairV, Beq, Aeq]
    exact grow (bound (bitsB _ hd _) (bitsB _ hd _)) (by decide : 128 ≤ 512)

private theorem mergeHit (d x y : Nat) (hd : d+1 ≤ 6) (hx : x < ImportWord.limit (d+1)) :
    Hit (2^4095) (merge d) (Nat.pair (word (d+1) x) (word (d+1) y)) := by
  let n := Nat.pair (word (d+1) x) (word (d+1) y)
  have X : n < 2^4095 := grow (bound (bitsB _ hd _) (bitsB _ hd _)) (by decide : 128 ≤ 4095)
  have prod : Hit (2^4095) (comp (product (d+1)) (pair fst fst)) n := by
    apply chain (both (f X) (f X))
    simp only [pair, fst, n, Nat.unpair_pair]
    exact productBelow _ _ _ hd hx
  apply chain (both prod (s X))
  simp only [pair, comp, fst, snd, n, Nat.unpair_pair, product_value _ _ _ hx]
  exact widen (plusHit _ _ _ hd) (by decide)

theorem convertBelow (d n : Nat) (hd : d ≤ 6) (h : n < ImportWord.limit d) :
    Hit (2^4095) (convert d) n := by
  induction d generalizing n with
  | zero => exact idHit (grow (show B 1 n from h) (by decide))
  | succ d ih =>
    obtain ⟨a,b,rfl⟩ : ∃ a b, Nat.pair a b = n := ⟨_,_,Nat.pair_unpair n⟩
    have maxB : max a b < ImportWord.limit d := by
      have l := Nat.max_sq_add_min_le_pair a b
      rw [limit_succ, ← pow_two] at h
      by_contra! too
      exact (Nat.pow_le_pow_left too 2).not_gt (by omega)
    rw [max_lt_iff] at maxB
    have d' : d ≤ 6 := by omega
    have X : Nat.pair a b < 2^4095 := grow (show B (2^(d+1)) _ from h)
      ((Nat.pow_le_pow_right (by decide) hd).trans (by decide : 2^6 ≤ 4095))
    have stepA : Hit (2^4095) (comp (convert d) fst) (Nat.pair a b) := chain (f X) (by simpa only [fst, Nat.unpair_pair] using ih a d' maxB.1)
    have stepB : Hit (2^4095) (comp (convert d) snd) (Nat.pair a b) := chain (s X) (by simpa only [snd, Nat.unpair_pair] using ih b d' maxB.2)
    have pre := both (idHit X) (both stepA stepB)
    let child := pair (comp (convert d) fst) (comp (convert d) snd)
    have data : Scalar.value (pair arg child) (Nat.pair a b) =
        Nat.pair (Nat.pair a b) (Nat.pair (word d a) (word d b)) := by
      simp only [pair, arg, id_eq, child, comp, fst, snd, Nat.unpair_pair, convert_value _ _ maxB.1,
        convert_value _ _ maxB.2]
    have m : Hit (2^4095) (shell d) (Scalar.value (pair arg child) (Nat.pair a b)) := by
      rw [data]
      exact shellHit _ _ _ hd maxB.1 maxB.2
    apply chain (chain pre m)
    rw [compV, data, shell_value _ _ _ maxB.1 maxB.2]
    have growD : ImportWord.limit d ≤ ImportWord.limit (d+1) := by
      rw [limit_succ]
      exact Nat.le_mul_of_pos_right _ (ImportWord.positive _)
    split
    · exact mergeHit _ _ _ hd (maxB.2.trans_le growD)
    · exact mergeHit _ _ _ hd (maxB.1.trans_le growD)

#print axioms convertBelow
end Roadmap45.ContextBuild

