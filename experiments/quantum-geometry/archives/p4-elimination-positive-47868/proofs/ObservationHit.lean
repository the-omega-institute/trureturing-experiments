import OutputReader
import BoundedMove

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.Bounded

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.P4Radix.LoadCheck
open D5.S0.Rewriting.TypedSKValueCodec (packRun)
open Lax51Proofs.RamToTM (bitsValue)
open Roadmap45.RandomAccessTape (Window)
open Roadmap45.IndexedTapeBlock (readDigit)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd lit inc comp pair add sub
  add_value sub_value choose dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private branch from Branch06
open private lessFlag lessFlag_value from PairBoundaryCode
open private constant constant_value from SharedROM
open private bitsValue_bound from D5.S0.Rewriting.TypedSKValueCodec
open private headers from BoundedMove

/-- The original add can use a coordinate of up to 256. Its unary
counter is a five-bit prefix value or a read offset, at most 64. -/
private theorem addBounded {k x : Nat} {a b : Scalar}
    (h : enough k) (ha : Hit k a x) (hb : Hit k b x)
    (av : Scalar.value a x ≤ 256) (bv : Scalar.value b x ≤ 64) :
    Hit k (add a b) x := by
  apply chain (both ha hb)
  simp only [pair]
  have iter (j : Nat) : ((Scalar.value inc)^[j]) (Scalar.value a x) =
      Scalar.value a x + j := by
    induction j with
    | zero => simp
    | succ j ih => rw [Function.iterate_succ_apply', ih]; rfl
  apply loopHit _ _ _ (2^2048) _ (av.trans_lt (by decide)) bv le_rfl (slack h bv)
  · intro j hj
    rw [iter]
    exact i (by omega)
  · intro j hj
    rw [iter]
    unfold B
    omega

private theorem rightLengthHit {k x : Nat} (full : x < k) :
    Hit k (comp snd lengths) x := by
  have outer : x.unpair.1 < k := (Nat.unpair_left_le _).trans_lt full
  have loc : x.unpair.1.unpair.2 < k := (Nat.unpair_right_le _).trans_lt outer
  have rl : x.unpair.1.unpair.2.unpair.2 < k := (Nat.unpair_right_le _).trans_lt loc
  exact chain (chain (chain (f full) (s outer)) (s loc)) (s rl)

private theorem atOffsetOn {k x : Nat} (h : enough k) (hx : B 1024 x)
    (w : Window) (inv : w.Invariant) (size : w.cells.size = 256) (alphabet : Alphabet w)
    (posValue : Scalar.value index x = w.pos)
    (lenValue : Scalar.value (comp snd lengths) x = w.rightLen)
    (digitData : x.unpair.2 = data w) (j : Nat) (hj : j ≤ 5) :
    Hit k (atOffset j) x := by
  let off := constant j
  let present := comp lessFlag (pair off (comp snd lengths))
  let arg := pair (add index off) snd
  have full := big h hx
  have room := inv.1.2
  rw [size] at room
  have offHit : Hit k off x := fixed h hx (hj.trans_lt (by decide))
  have test : Hit k present x := by
    apply chain (both offHit (rightLengthHit full))
    simp only [pair, off, constant_value, lenValue]
    exact lessHit h (hj.trans_lt (by decide)) (by omega)
  have flag : Scalar.value present x = if j < w.rightLen then 1 else 0 := by
    rw [show Scalar.value present x =
      (if j < Scalar.value (comp snd lengths) x then 1 else 0) by
        simp only [present, comp, pair, off, constant_value, lessFlag_value]; rfl]
    rw [lenValue]
  have flagSmall : B 512 (Scalar.value present x) := by
    rw [flag]; unfold B; split <;> decide
  have args : Hit k arg x := both
    (addBounded h (headers full).2 offHit (by rw [posValue]; omega)
      (by simp only [off, constant_value]; omega)) (s full)
  have argsVal : Scalar.value arg x = Nat.pair (w.pos+j) (data w) := by
    simp only [arg, pair, add_value, posValue, off, constant_value, snd, digitData]
  change Hit k (dispatch present (lit 0) (comp (readDigit 8) arg)) x
  refine @dispatchWide k x present (lit 0) (comp (readDigit 8) arg)
    h hx test flagSmall ?_ ?_
  · intro _
    exact ⟨simple h hx 0 (by decide), by simp only [lit, B]; decide⟩
  · intro active
    have inside : j < w.rightLen := by rw [flag] at active; split at active <;> omega
    have inRange : w.pos+j < 2^8 := by omega
    have hit : Hit k (readDigit 8) (Nat.pair (w.pos+j) (data w)) :=
      readHit h 8 0 (w.pos+j) (by decide) (Nat.zero_le _) (by omega) _ alphabet
    refine ⟨chain args (argsVal.symm ▸ hit), ?_⟩
    have read := Roadmap45.IndexedTapeBlock.read_digit_correct 8
      (fun i => (w.read i).val) (w.pos+j) inRange
    rw [Scalar.correct, Part.some_inj] at read
    simp only [comp, argsVal, data, read]
    exact (alphabet _).trans_le (by decide)

private theorem frameOffsets {k : Nat} (h : enough k) (w : Window)
    (inv : w.Invariant) (size : w.cells.size = 256) (alphabet : Alphabet w) (t q : Nat)
    (ht : t < 8) (hq : q < 4096) (j : Nat) (hj : j ≤ 5) :
    Hit k (atOffset j) (frame t q w) ∧ Scalar.value (atOffset j) (frame t q w) ≤ 3 := by
  refine ⟨atOffsetOn h (frame_bound w inv size alphabet t q ht hq) w inv size alphabet
    ?_ ?_ ?_ j hj, ?_⟩
  · simp only [index, frame, location, comp, fst, snd, Nat.unpair_pair]
  · simp only [lengths, frame, location, comp, fst, snd, Nat.unpair_pair]
  · simp only [frame, Nat.unpair_pair]
  · rw [offset_exact w inv size]
    split
    · exact Nat.le_of_lt_succ (alphabet _)
    · omega
private theorem equalHit {k x target : Nat} {a : Scalar}
    (h : enough k) (hx : B 1024 x) (ha : Hit k a x)
    (av : Scalar.value a x ≤ 8) (tv : target ≤ 8) :
    Hit k (isEqual a target) x := by
  have litHit := simple h hx target (tv.trans (by decide))
  have l := subHit h ha litHit (av.trans (by decide)) (tv.trans (by decide))
  have r := subHit h litHit ha (tv.trans (by decide)) (av.trans (by decide))
  have diffs := addBounded h l r
    (by simp only [sub_value, lit]; omega) (by simp only [sub_value, lit]; omega)
  apply tinyChoice h hx diffs _ 1 0 le_rfl (by decide)
  simp only [add_value, sub_value, lit, B]
  omega

private theorem dispatchSmall {k x : Nat} {p a b : Scalar}
    (h : enough k) (hx : B 1024 x)
    (test : Hit k p x) (flag : Scalar.value p x ≤ 1)
    (ha : Hit k a x) (av : B 512 (Scalar.value a x))
    (hb : Hit k b x) (bv : B 512 (Scalar.value b x)) :
    Hit k (dispatch p a b) x :=
  dispatchWide h hx test (small (by decide) flag) (fun _ => ⟨ha,av⟩) (fun _ => ⟨hb,bv⟩)

private theorem chosenValueSmall {x : Nat} {p a b : Scalar}
    (av : B 512 (Scalar.value a x)) (bv : B 512 (Scalar.value b x)) :
    B 512 (Scalar.value (dispatch p a b) x) := by
  rw [dispatch_value]
  split <;> assumption


private theorem flagSmall {x : Nat} (a : Scalar) (target : Nat) :
    Scalar.value (isEqual a target) x ≤ 1 := by
  rw [isEqual_exact]
  split <;> omega

/-- The bound applies before assuming a legal terminal format. Reading a
malformed prefix still visits only the original bounded scalar branches. -/
private theorem prefixHit {k x : Nat} (h : 2^2049 < k) (hx : B 1024 x)
    (digits : ∀ j ≤ 5, Hit k (atOffset j) x ∧ Scalar.value (atOffset j) x ≤ 3)
    (n j : Nat) (width : j+n ≤ 5) :
    Hit k (readPrefix n j) x ∧ Scalar.value (readPrefix n j) x < 2^(n+1) := by
  have zero := simple h.le hx 0 (by decide)
  have zeroSmall : B 512 (Scalar.value (lit 0) x) := by simp only [lit, B]; decide
  induction n generalizing j with
  | zero =>
    have d := digits j (by omega)
    rw [readPrefix]
    refine ⟨dispatchSmall h.le hx (equalHit h.le hx d.1 (by omega) (by decide))
      (flagSmall _ _) zero zeroSmall (simple h.le hx 1 (by decide))
      (by simp only [lit, B]; decide), ?_⟩
    simp only [dispatch_value, lit]
    split <;> decide
  | succ n ih =>
    let tail := readPrefix n (j+1)
    have d := digits j (by omega)
    have prior := ih (j+1) (by omega)
    have tailHit : Hit k tail x := prior.1
    have tailFit : Scalar.value tail x < 2^(n+1) := prior.2
    have pow : 2^(n+1) ≤ 32 :=
      Nat.pow_le_pow_right (by decide) (show n+1 ≤ 5 by omega)
    have tailBound : Scalar.value tail x ≤ 31 := by omega
    let one := add tail tail
    let two := choose tail (lit 0) (add (lit 1) one)
    have oneHit : Hit k one x := addBounded h.le tailHit tailHit (by omega) (by omega)
    have oneBound : Scalar.value one x ≤ 62 := by simp only [one, add_value]; omega
    have oneSmall : B 512 (Scalar.value one x) := by unfold B; omega
    have tailSmall : B 512 (Scalar.value tail x) := by unfold B; omega
    have twoHit : Hit k two x :=
      shortcut h hx tail _ tailHit tailSmall 0 (by decide) (fun _ =>
        addBounded h.le (simple h.le hx 1 (by decide)) oneHit (by simp only [lit]; decide)
          (by omega))
    have twoSmall : B 512 (Scalar.value two x) := by
      simp only [two, choose, add_value, lit, B]
      split <;> omega
    let other := dispatch (isEqual (atOffset j) 2) (lit 0) two
    have otherHit : Hit k other x := dispatchSmall h.le hx
      (equalHit h.le hx d.1 (by omega) (by decide)) (flagSmall _ _)
      zero zeroSmall twoHit twoSmall
    have otherSmall : B 512 (Scalar.value other x) := chosenValueSmall zeroSmall twoSmall
    rw [readPrefix]
    refine ⟨dispatchSmall h.le hx (equalHit h.le hx d.1 (by omega) (by decide))
      (flagSmall _ _) otherHit otherSmall oneHit oneSmall, ?_⟩
    have pow2 : 2^(n+1+1) = 2^(n+1) + 2^(n+1) := by rw [Nat.pow_succ, Nat.mul_two]
    simp only [dispatch_value, choose, add_value, lit, pow2]
    change (if Scalar.value (isEqual (atOffset j) 1) x = 0 then
      (if Scalar.value (isEqual (atOffset j) 2) x = 0 then 0 else
        if Scalar.value tail x = 0 then 0 else 1 + (Scalar.value tail x + Scalar.value tail x))
      else Scalar.value tail x + Scalar.value tail x) < 2^(n+1) + 2^(n+1)
    split <;> (try split) <;> (try split) <;> omega


private theorem frameTagHit {k x : Nat} (full : x < k) : Hit k tag x := by
  have first : x.unpair.1 < k := (Nat.unpair_left_le _).trans_lt full
  have second : x.unpair.1.unpair.1 < k := (Nat.unpair_left_le _).trans_lt first
  exact chain (chain (f full) (f first)) (f second)

private theorem readFiveHit {k x : Nat} (h : 2^2049 < k) (hx : B 1024 x)
    (tagBound : Scalar.value tag x ≤ 7)
    (digits : ∀ j ≤ 5, Hit k (atOffset j) x ∧ Scalar.value (atOffset j) x ≤ 3) :
    Hit k readFive x := by
  let answer := readPrefix 5 0
  let permitted := choose (isEqual tag 5) (isEqual tag 4) (lit 1)
  let strip := sub answer (lit 32)
  let result := pair tag (pair (lit 5) strip)
  let nonempty := dispatch answer (lit 0) result
  have full := big h.le hx
  have previous : enough (k-1) := by unfold enough; omega
  have tagNow := frameTagHit full
  have tagBefore := frameTagHit (big previous hx)
  have test := equalHit h.le hx tagNow (by omega) (target:=5) (by decide)
  have allowedNow := equalHit h.le hx tagNow (by omega) (target:=4) (by decide)
  have allowedBefore := equalHit previous hx tagBefore (by omega) (target:=4) (by decide)
  have zero := simple h.le hx 0 (by decide)
  have zeroSmall : B 512 (Scalar.value (lit 0) x) := by simp only [lit, B]; decide
  have guardHit : Hit k permitted x := by
    refine branch h.le hx test (small (by decide) (flagSmall tag 5)) allowedNow allowedBefore ?_
      (fun _ => simple h.le hx 1 (by decide))
    intro _
    have bounded : B 1024 (Nat.pair 0 (Scalar.value (isEqual tag 4) x)) :=
      bound (p:=512) (by unfold B; decide) (small (by decide) (flagSmall tag 4))
    exact ok (bound hx bounded) (cap h.le _ (by decide))
  have guardBound : Scalar.value permitted x ≤ 1 := by
    simp only [permitted, choose, lit]
    split
    · exact flagSmall tag 4
    · omega
  have answerReady : Hit k answer x ∧ Scalar.value answer x < 64 :=
    prefixHit h hx digits 5 0 (by decide)
  obtain ⟨answerHit, answerBound⟩ := answerReady
  have answerSmall : B 512 (Scalar.value answer x) := by unfold B; omega
  have stripHit : Hit k strip x := subHit h.le answerHit (simple h.le hx 32 (by decide))
    (by omega) (by simp only [lit]; decide)
  have stripSmall : B 64 (Scalar.value strip x) := by simp only [strip, sub_value, lit, B]; omega
  have resultHit : Hit k result x := both tagNow (both (simple h.le hx 5 (by decide)) stripHit)
  have resultSmall : B 512 (Scalar.value result x) := by
    simp only [result, pair, lit]
    have tagSmall : B 128 (Scalar.value tag x) := by unfold B; omega
    exact grow (bound tagSmall (bound (p:=64) (by unfold B; decide) stripSmall)) (by decide)
  have nonemptyHit : Hit k nonempty x :=
    dispatchWide h.le hx answerHit answerSmall (fun _ => ⟨zero, zeroSmall⟩)
      (fun _ => ⟨resultHit, resultSmall⟩)
  have nonemptySmall : B 512 (Scalar.value nonempty x) := chosenValueSmall zeroSmall resultSmall
  exact dispatchSmall h.le hx guardHit guardBound zero zeroSmall nonemptyHit nonemptySmall

/-- The unchanged observer, with the actual terminal window as its only
runtime input. These are logical conditions on the first six right cells. -/
theorem observationEvaln {k : Nat} (h : 2^2049 < k)
    (w : Window) (inv : w.Invariant) (size : w.cells.size = 256) (alphabet : Alphabet w)
    (b : Bool) (bs : List Bool) (length : bs.length = 5) (present : 5 < w.rightLen)
    (symbols : ∀ j : Fin bs.length, w.read (w.pos+j.val) = bitWord bs[j.val])
    (delimiter : w.read (w.pos+5) = 3) :
    observation.evaln k (frame (if b then 5 else 4) 0 w) = some (packRun (.ok (b,bs))) := by
  let t := if b then 5 else 4
  let x := frame t 0 w
  have tBound : t < 8 := by cases b <;> decide
  have hx : B 1024 x := frame_bound w inv size alphabet t 0 tBound (by decide)
  have tagValue : Scalar.value tag x = t := by
    simp only [x, tag, comp, fst, frame, Nat.unpair_pair]
  have digitHit : ∀ j ≤ 5, Hit k (atOffset j) x ∧ Scalar.value (atOffset j) x ≤ 3 :=
    frameOffsets h.le w inv size alphabet t 0 tBound (by decide)
  have hit : Hit k readFive x := readFiveHit h hx (by rw [tagValue]; omega) digitHit
  have value := observation_exact w inv size b bs length present symbols delimiter
  rw [observation, Scalar.correct, Part.some_inj] at value
  change observation.evaln k x = some (packRun (.ok (b,bs)))
  rw [← value]
  exact hit

theorem observationAtCap
    (w : Window) (inv : w.Invariant) (size : w.cells.size = 256) (alphabet : Alphabet w)
    (b : Bool) (bs : List Bool) (length : bs.length = 5) (present : 5 < w.rightLen)
    (symbols : ∀ j : Fin bs.length, w.read (w.pos+j.val) = bitWord bs[j.val])
    (delimiter : w.read (w.pos+5) = 3) :
    observation.evaln (2^4096) (frame (if b then 5 else 4) 0 w) =
      some (packRun (.ok (b,bs))) :=
  observationEvaln (by decide +kernel) w inv size alphabet b bs length present symbols delimiter

#print axioms observationEvaln
#print axioms observationAtCap

end Roadmap45.IndexedWindow.Bounded
