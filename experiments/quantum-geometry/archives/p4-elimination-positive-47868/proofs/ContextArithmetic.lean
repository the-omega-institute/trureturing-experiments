import ContextWidthCapacity
import ScanActionCapacity
import Batteries.Tactic.OpenPrivate
set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ContextBuild
open Nat.Partrec (Code)
open D5.S0.Rewriting
open P4Radix.LoadCheck
open IndexedWindow.Bounded (enough big dispatchWide)
open private Scalar Scalar.code Scalar.value arg lit fst snd inc comp pair pred
  repeatStep add add_value sub sub_value divide divide_value divideStep dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode
open private branch from Branch06
open private capLow from Loop
open private addSmall from ScanActionCapacity
open private compareAdmissible from PositiveFrontCapacity
open private lessFlag lessFlag_value from PairBoundaryCode
open private throughPair from PairPredecessor
open private rows addRow addRow_value multiply multiply_value shell shell_value splitShell productAndTail finish from PairHalf


theorem boundedLoop (a n k goal : Nat) (step : Scalar) (ha : B 512 a) (hn : n < 2^24)
    (base : 2^2048 ≤ goal) (hk : goal + n ≤ k)
    (body : ∀ j < n, Hit goal step ((Scalar.value step)^[j] a))
    (size : ∀ j < n, B 512 ((Scalar.value step)^[j] a)) :
    Hit k (repeatStep step) (Nat.pair a n) := by
  induction n generalizing k with
  | zero =>
    have n0 := ok (bound ha (show B 512 0 from (by decide : 0 < 2^512))) (capLow (by omega : 2^2048 ≤ k) 1024 (by decide))
    have base := idHit (ok ha (capLow (by omega : 2^2048 ≤ k) 512 (by decide)))
    cases k with
    | zero => omega
    | succ k =>
      simp only [Hit, repeatStep, Code.evaln.eq_8, Option.bind_eq_bind, Nat.lt_succ_iff.mp n0,
        Nat.unpaired, Nat.unpair_pair, Function.iterate_zero_apply]
      exact base
  | succ n ih =>
    have here : 2^2048 ≤ k := by omega
    have capN : B 512 (n+1) := hn.trans (by decide : 2^24 < 2^512)
    have capA := ok (bound ha capN) (capLow here 1024 (by decide))
    let y := (Scalar.value step)^[n] a
    have ysize : B 512 y := size n (by omega)
    have c1 := bound (show B 512 n from (Nat.lt_succ_self n).trans capN) ysize
    have pack := ok (bound (grow ha (by decide : 512 ≤ 1024)) c1) (capLow here 2048 (by decide))
    have more := widen (body n (by omega)) (show goal ≤ k by omega)
    cases k with
    | zero => omega
    | succ k =>
      have earlier := ih k (by omega) (by omega)
        (fun j hj => body j (by omega))
        (fun j hj => size j (by omega))
      simp only [Hit, repeatStep, Code.evaln.eq_8, Option.bind_eq_bind, Nat.lt_succ_iff.mp capA,
        Nat.unpaired, Nat.unpair_pair, Function.iterate_succ_apply']
      change (Code.evaln k _ (Nat.pair a n)).bind _ = _
      simp only [Hit, repeatStep, Nat.unpair_pair] at earlier
      rw [earlier]
      have A : Nat.pair a (Nat.pair n ((Scalar.value step)^[n] a)) ≤ k := Nat.lt_succ_iff.mp pack
      have B' : Nat.pair n ((Scalar.value step)^[n] a) ≤ k :=
        Nat.lt_succ_iff.mp (ok c1 (capLow here 1024 (by decide)))
      simp [Code.evaln.eq_7, Code.evaln.eq_5, A, B']
      exact more

private theorem predecessor {k x : Nat} (h : 2^2048 ≤ k) (hx : x < 2^128) : Hit k pred x := by
  have X : x < k := hx.trans (lt_of_lt_of_le (by decide : 2^128 < 2^2048) h)
  have pre := both (constHit X (show 0 < k by omega)) (idHit X)
  have H (m : Nat) (hm : m < 2^128) (j : Nat) (big : 2^1024 + m ≤ j) :
      Code.evaln j (.prec .zero (.comp .left .right)) (Nat.pair 0 m) = some (m-1) := by
    induction m generalizing j with
    | zero =>
      cases j with
      | zero => omega
      | succ j => simp [Code.evaln, Nat.unpaired, Nat.pair]
    | succ m ih =>
      have cap' : Nat.pair 0 (m+1) < j :=
        ok (bound (show B 256 0 from (by decide : 0 < 2^256)) (show B 256 (m+1) from hm.trans (by decide : 2^128 < 2^256)))
          ((Nat.pow_le_pow_right (by decide) (by decide : 512 ≤ 1024)).trans (by omega))
      have in2 : Nat.pair m (m-1) < 2^512 :=
        bound (show B 256 m from (Nat.lt_succ_self m).trans (hm.trans (by decide : 2^128 < 2^256)))
          (show B 256 (m-1) from (Nat.sub_le m 1).trans_lt ((Nat.lt_succ_self m).trans (hm.trans (by decide : 2^128 < 2^256))))
      have cap2 := in2.trans_le ((Nat.pow_le_pow_right (by decide) (by decide : 512 ≤ 1024)).trans
          (show 2^1024 ≤ j by omega))
      have cap3 := ok (bound (show B 512 0 from (by decide : 0 < 2^512)) in2) (show 2^1024 ≤ j by omega)
      cases j with
      | zero => omega
      | succ j =>
        simp only [Code.evaln.eq_8, Option.bind_eq_bind, Nat.lt_succ_iff.mp cap', Nat.unpaired,
          Nat.unpair_pair]
        change (Code.evaln j _ (Nat.pair 0 m)).bind _ = _
        rw [ih (by omega) j (by omega)]
        simp [Code.evaln, Nat.lt_succ_iff.mp cap3, Nat.lt_succ_iff.mp cap2]
  have t : 2^1024 + x ≤ k := by
    have t := Nat.pow_le_pow_right (by decide : 0 < 2) (by decide : 1025 ≤ 2048)
    rw [pow_succ] at t
    omega
  cases k with
  | zero => omega
  | succ k =>
    simp only [Hit, pred, Code.evaln.eq_7, Option.bind_eq_bind, Nat.lt_succ_iff.mp X]
    rw [show Code.evaln (k+1) (.pair .zero Code.id) x = some (Nat.pair 0 x) from pre]
    exact H x hx _ t


private theorem smallDivision (a b : Nat) (ha : a < 2^24) (hb : b ≤ 1) :
    Hit (2^2049) (divideStep 2) (Nat.pair a b) := by
  let x := Nat.pair a b
  let k := 2^2049
  have w : x < 2^50 := by
    exact grow (bound (p:=24) ha (by unfold B; omega)) (by decide)
  have lt : x < k := by unfold k; omega
  have low : x < k - 1 := by unfold k; omega
  have H : B 1024 x := by unfold B; omega
  have left := f lt
  have right := s lt
  have S : Scalar.value snd x = b := by simp [x,snd]
  have F : Scalar.value fst x = a := by simp [x,fst]
  have test := subHit (k:=k) le_rfl (constHit lt (n:=2) (by unfold k; omega))
    (chain right (i (by rw [S]; unfold k; omega))) (by simp [lit])
      (by simp only [comp, inc, S]; omega)
  have flag : B 512 (Scalar.value (sub (lit 2) (comp inc snd)) x) := by
    simp only [sub_value, lit, comp, inc, S]
    unfold B
    omega
  apply branch (k:=k) le_rfl H test flag
  · exact both (chain left (i (by rw [F]; unfold k; omega))) (constHit lt (by unfold k; omega))
  · exact both (chain (f low) (i (by rw [F]; unfold k; omega))) (constHit low (by unfold k; omega))
  · intro _
    have m : Nat.pair (a+1) 0 < 2^50 := by
      exact bound (p:=25) (show B 25 (a+1) from by unfold B; omega) (by unfold B; decide)
    simp only [pair, comp, inc, lit, F]
    apply ok (bound H _ ) (cap (k:=k) le_rfl 2048 (by decide))
    exact grow (bound (show B 50 0 from (by decide : 0 < 2^50)) m) (by decide)
  · intro _
    exact both left (chain right (i (by rw [S]; unfold k; omega)))

private theorem halfLoop {k x : Nat} (kB : 2^2050 ≤ k) (hx : x < 2^24) : Hit k (divide 2) x := by
  have t : 2^2049 + x ≤ k := by
    have y := (Nat.pow_le_pow_right (by decide) (by decide : 2050 ≤ 2050)).trans kB
    rw [pow_succ] at y
    omega
  apply chain (both (constHit (by omega) (n:=0) (by omega)) (idHit (by omega)))
  simp only [pair, lit, arg, id_eq]
  apply boundedLoop _ _ _ (2^2049) _ (show B 512 (Nat.pair 0 0) from (by decide : Nat.pair 0 0 < 2^512))
    (by omega) (by decide) t
  · intro j hj
    have r : ((Scalar.value (divideStep 2))^[j]) (Nat.pair 0 0) = Nat.pair (j/2) (j%2) := by
      have h := divide_value 2 rfl j
      simpa only [divide, comp, repeatStep, pair, lit, arg, id_eq, Nat.unpair_pair, show Nat.pair 0 0 = 0 by rfl] using h
    rw [r]
    exact smallDivision _ _ (by omega) (by omega)
  · intro j hj
    have r : ((Scalar.value (divideStep 2))^[j]) (Nat.pair 0 0) = Nat.pair (j/2) (j%2) := by
      have h := divide_value 2 rfl j
      simpa only [divide, comp, repeatStep, pair, lit, arg, id_eq, Nat.unpair_pair, show Nat.pair 0 0 = 0 by rfl] using h
    rw [r]
    exact bound (show B 256 (j/2) from (by unfold B; omega)) (show B 256 (j%2) from (by unfold B; omega))



theorem halfHit {k x : Nat} (hk : 2^4095 ≤ k) (hx : x < 2^20) : Hit k P4PairHalf.halve x := by
  have enoughK : enough k := by unfold enough; omega
  have mid : 2^2050 ≤ k := by omega
  have half (a : Nat) (ha : a < 2^24) : Hit k (divide 2) a := halfLoop mid ha
  have pairSmall {a b : Nat} (ha : a < 2^24) (hb : b < 2^24) : B 512 (Nat.pair a b) :=
    grow (bound (p:=24) ha hb) (by decide)
  have shellHit {a b : Nat} (ha : a < 2^10) (hb : b < 2^10) :
      Hit k shell (Nat.pair a b) := by
    have entry := pairSmall (a:=a) (b:=b) (by omega) (by omega)
    have fit := big enoughK (grow entry (by decide))
    apply dispatchWide enoughK (grow entry (by decide))
      (compareAdmissible enoughK (grow (p:=10) ha (by decide)) (grow (p:=10) hb (by decide)))
    · simp only [lessFlag_value, B]
      split <;> decide
    · intro _
      refine ⟨both (f fit) (addSmall enoughK (f fit) (s fit) ?_ ?_), ?_⟩
      · simp only [fst, Nat.unpair_pair]; omega
      · simp only [snd, Nat.unpair_pair]; omega
      · simp only [pair, fst, snd, add_value, Nat.unpair_pair]
        exact pairSmall (by omega) (by omega)
    · intro _
      refine ⟨both (s fit) (f fit), ?_⟩
      simp only [pair, fst, snd, Nat.unpair_pair]
      exact pairSmall (by omega) (by omega)
  have mul (m n : Nat) (hm : m < 2^10) (hn : n ≤ m) : Hit k multiply (Nat.pair m n) := by
    have fit := big enoughK (grow (pairSmall (a:=m) (b:=n) (by omega) (by omega)) (by decide))
    have start := both (both (constHit fit (n:=0) (by omega)) (f fit)) (s fit)
    have value (j : Nat) (hj : j ≤ n) : m*j < 2^20 :=
      (Nat.mul_lt_mul_of_lt_of_le hm (show j ≤ 2^10 by omega) (by decide)).trans_le (by decide)
    have iter (j : Nat) : ((Scalar.value addRow)^[j]) (Nat.pair 0 m) = Nat.pair (m*j) m := by
      rw [rows, Nat.zero_add]
    apply chain (chain start ?_)
    · apply f
      simp only [comp, pair, fst, snd, lit, repeatStep, Nat.unpair_pair, iter]
      exact big enoughK (grow (pairSmall (by have := value n le_rfl; omega) (by omega)) (by decide))
    · simp only [pair, fst, snd, lit, Nat.unpair_pair]
      apply boundedLoop _ _ _ (2^2049) _ (pairSmall (by decide) (by omega)) (by omega) (by decide) (by omega)
      · intro j hj
        rw [iter]
        have v := value j hj.le
        have ok := big (k:=2^2049) le_rfl (grow (pairSmall (a:=m*j) (b:=m) (by omega) (by omega)) (by decide))
        exact both (addSmall le_rfl (f ok) (s ok) (by simp only [fst, Nat.unpair_pair]; omega)
          (by simp only [snd, Nat.unpair_pair]; omega)) (s ok)
      · intro j hj
        rw [iter]
        have := value j hj.le
        exact pairSmall (by omega) (by omega)
  have finishHit (a b c : Nat) (ha : a < 2^24) (hb : b < 2^24) (hc : c < 2^24) :
      Hit k finish (Nat.pair a (Nat.pair b c)) := by
    let y := Nat.pair a (Nat.pair b c)
    have yFit : y < k := big enoughK (bound (grow (p:=24) ha (by decide)) (pairSmall hb hc))
    have r := (Nat.unpair_right_le y).trans_lt yFit
    exact both (addSmall enoughK (f yFit) (chain (s yFit) (f r))
      (by simp only [fst, y, Nat.unpair_pair]; exact ha)
      (by simp only [comp, fst, snd, y, Nat.unpair_pair]; exact hb)) (chain (s yFit) (s r))
  have splitHit (m o : Nat) (hm : m < 2^10) (ho : o < 2^11) : Hit k splitShell (Nat.pair m o) := by
    let t := Nat.pair (Nat.pair m o) (Nat.pair (m/2) (m%2))
    have fit := big enoughK (grow (pairSmall (a:=m) (b:=o) (by omega) (by omega)) (by decide))
    have halfM := half m (by omega)
    have start := both (idHit fit) (chain (f fit) (show Hit k (divide 2) (Scalar.value fst (Nat.pair m o)) by
      simpa only [fst, Nat.unpair_pair] using halfM))
    apply chain start
    simp only [pair, arg, id_eq, comp, fst, Nat.unpair_pair, divide_value 2 rfl]
    have okT : B 1024 t := bound (pairSmall (by omega) (by omega)) (pairSmall (by omega) (by omega))
    have full := big enoughK okT
    have left := (Nat.unpair_left_le t).trans_lt full
    have right := (Nat.unpair_right_le t).trans_lt full
    let mRead := comp fst fst
    let rem := comp snd fst
    let small := dispatch (comp snd snd) rem (add rem mRead)
    have mHit : Hit k mRead t := chain (f full) (f left)
    have oHit : Hit k rem t := chain (f full) (s left)
    have qHit := chain (s full) (f right)
    have bitHit := chain (s full) (s right)
    have sm : Hit k small t := by
      apply dispatchWide enoughK okT bitHit
      · simp only [comp, snd, t, Nat.unpair_pair, B]; omega
      · exact fun _ => ⟨oHit, by simp only [rem, comp, snd, fst, t, Nat.unpair_pair, B]; omega⟩
      · refine fun _ => ⟨addSmall enoughK oHit mHit ?_ ?_, ?_⟩ <;>
          simp only [rem, mRead, comp, snd, fst, t, Nat.unpair_pair, add_value, B] <;> omega
    have smallFit : Scalar.value small t < 2^24 := by
      simp only [small, dispatch_value, rem, mRead, comp, snd, fst, t, Nat.unpair_pair, add_value]
      split <;> omega
    have sq : Hit k (comp multiply (pair mRead (comp fst snd))) t := by
      apply chain (both mHit qHit)
      simp only [pair, mRead, comp, fst, snd, t, Nat.unpair_pair]
      exact mul _ _ hm (Nat.div_le_self _ _)
    have out := both sq (chain sm (half _ smallFit))
    have toFinish : Hit k finish (Scalar.value (pair (comp multiply (pair mRead (comp fst snd)))
        (comp (divide 2) small)) t) := by
      simp only [comp, pair, mRead, fst, snd, t, Nat.unpair_pair, divide_value 2 rfl, multiply_value]
      have prod : m*(m/2) < 2^24 :=
        (Nat.mul_lt_mul_of_lt_of_le hm (show m/2 ≤ 2^10 by omega) (by decide)).trans_le (by decide)
      exact finishHit _ _ _ prod (show Scalar.value small t / 2 < 2^24 by omega)
        (show Scalar.value small t % 2 < 2^24 by omega)
    exact chain out toFinish
  obtain ⟨a,b,rfl⟩ : ∃ a b, Nat.pair a b = x := ⟨_,_,Nat.pair_unpair x⟩
  have root : max a b < 2^10 := by
    have lower := Nat.max_sq_add_min_le_pair a b
    by_contra! bad
    have sq := Nat.pow_le_pow_left bad 2
    omega
  rw [max_lt_iff] at root
  apply chain (shellHit root.1 root.2)
  rw [shell_value]
  split
  · exact splitHit _ _ root.2 (by omega)
  · exact splitHit _ _ root.1 (by omega)

#print axioms halfHit
end Roadmap45.ContextBuild
