import BoundedRoute
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.Bounded

open D5.S0.Computability.WordNetwork
open Nat.Partrec (Code)
open RandomAccessTape (Window)
open D5.S0.Rewriting.P4Radix.LoadCheck
open private branch from Branch06
open private Scalar Scalar.value fst snd lit inc pred comp pair choose
  from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value from PairBoundaryCode
open private constant_value from SharedROM
open private leftOf from IndexedTapeBlock
open private constant from SharedROM
open private select from WideMove03

theorem simple {k x : Nat} (h : enough k) (hx : B 1024 x) (n : Nat) (small : n ≤ 2^24) :
    Hit k (lit n) x :=
  constHit (big h hx) (by unfold enough at h; omega)

theorem shortcut {k x : Nat} (h : 2^2049 < k) (hx : B 1024 x)
    (p y : Scalar) (test : Hit k p x) (flag : B 512 (Scalar.value p x))
    (n : Nat) (small : n ≤ 2^24) (active : Scalar.value p x ≠ 0 → Hit k y x) :
    Hit k (choose p (lit n) y) x := by
  have old : enough (k-1) := by unfold enough; omega
  refine branch h.le hx test flag (simple h.le hx n small) (simple old hx n small) ?_ active
  intro _
  have b : B 1024 (Nat.pair 0 n) :=
    grow (bound (p:=32) (by unfold B; decide) (by unfold B; omega)) (by decide)
  exact ok (bound hx b) (cap h.le _ (by decide))

private theorem projection {k x : Nat} (h : enough k) (_hx : B 1024 x)
    (s : Scalar) (a : Hit k s x) (small : Scalar.value s x ≤ 256) :
    Hit k (comp inc s) x ∧ Hit k (comp pred s) x := by
  have lt : Scalar.value s x < k := by unfold enough at h; omega
  refine ⟨chain a (i lt), chain a ?_⟩
  let m := Scalar.value s x
  have pre := both (constHit lt (show 0 < k by omega)) (idHit lt)
  have dec (v : Nat) (bound : v ≤ 256) (j : Nat) (big : 2^1024 + v ≤ j) :
      Code.evaln j (.prec .zero (.comp .left .right)) (Nat.pair 0 v) = some (v-1) := by
    induction v generalizing j with
    | zero =>
      cases j with
      | zero => omega
      | succ j => simp [Code.evaln, Nat.unpaired, Nat.pair]
    | succ v ih =>
      have a : Nat.pair 0 (v+1) < j := by
        have b : B 512 (Nat.pair 0 (v+1)) := D5.S0.Rewriting.P4Radix.LoadCheck.bound
          (p:=256) (by unfold B; decide) (by unfold B; omega)
        unfold B at b
        omega
      have b : B 512 (Nat.pair v (v-1)) := D5.S0.Rewriting.P4Radix.LoadCheck.bound
        (p:=256) (by unfold B; omega) (by unfold B; omega)
      have c : Nat.pair 0 (Nat.pair v (v-1)) < j :=
        ok (D5.S0.Rewriting.P4Radix.LoadCheck.bound (p:=512) (by unfold B; decide) b) (by omega)
      have d : Nat.pair v (v-1) < j := by unfold B at b; omega
      cases j with
      | zero => omega
      | succ j =>
        simp only [Code.evaln.eq_8, Option.bind_eq_bind, Nat.lt_succ_iff.mp a, Nat.unpaired, Nat.unpair_pair]
        change (Code.evaln j _ (Nat.pair 0 v)).bind _ = _
        rw [ih (by omega) j (by omega)]
        simp [Code.evaln, Nat.lt_succ_iff.mp c, Nat.lt_succ_iff.mp d]
  have t : 2^1024 + m ≤ k := by unfold enough at h; unfold m; omega
  cases k with
  | zero => omega
  | succ k =>
    simp only [Hit, pred, Code.evaln.eq_7, Option.bind_eq_bind, Nat.lt_succ_iff.mp lt]
    rw [show Code.evaln (k+1) (.pair .zero Code.id) m = some (Nat.pair 0 m) from pre]
    exact dec m small _ t

theorem placeInfo {k x : Nat} (h : 2^2049 < k) (hx : B 1024 x)
    (w : Window) (coord : Scalar.value index x = w.pos)
    (lens : Scalar.value lengths x = Nat.pair w.leftLen w.rightLen)
    (fit : w.Invariant) (size : w.cells.size = 256) (dir : Direction) :
    Hit k (nextLocation dir) x := by
  have room := fit.1
  unfold Window.Fits at room
  have full := big h.le hx
  have head := chain (f full) (s ((Nat.unpair_left_le _).trans_lt full))
  have pos : Hit k index x := chain head (f ((Nat.unpair_right_le _).trans_lt ((Nat.unpair_left_le _).trans_lt full)))
  have bothLen : Hit k lengths x :=
    chain head (s ((Nat.unpair_right_le _).trans_lt ((Nat.unpair_left_le _).trans_lt full)))
  have width := (Nat.unpair_right_le _).trans_lt ((Nat.unpair_right_le _).trans_lt ((Nat.unpair_left_le _).trans_lt full))
  have left : Hit k leftSize x := chain bothLen (f width)
  have right : Hit k rightSize x := chain bothLen (s width)
  have leftVal : Scalar.value leftSize x = w.leftLen := by simp only [leftSize, comp, lens, fst, Nat.unpair_pair]
  have rightVal : Scalar.value rightSize x = w.rightLen := by simp only [rightSize, comp, lens, snd, Nat.unpair_pair]
  have explicit : Hit k explicitRight x :=
    shortcut h hx rightSize rightSize right (by rw [rightVal]; unfold B; omega) 1 (by decide) (fun _ => right)
  have explicitVal : Scalar.value explicitRight x ≤ 256 := by
    simp only [explicitRight, choose, lit, rightVal]
    split <;> omega
  have pos' := projection h.le hx index pos (by rw [coord]; omega)
  have left' := projection h.le hx leftSize left (by rw [leftVal]; omega)
  have right' := projection h.le hx rightSize right (by rw [rightVal]; omega)
  have explicit' := projection h.le hx explicitRight explicit explicitVal
  cases dir with
  | stay => exact both pos (both left explicit)
  | left => exact both pos'.2 (both left'.2 explicit'.1)
  | right => exact both pos'.1 (both left'.1 right'.2)

theorem preparedBound (cmd : Nat) (small : cmd < 2^24) (w : Window)
    (inv : w.Invariant) (size : w.cells.size = 256) (valid : Alphabet w) :
    B 1024 (prepared cmd w) := by
  have room := inv.1
  unfold Window.Fits at room
  have lengthsFit : B 24 (Nat.pair w.leftLen w.rightLen) :=
    bound (p:=12) (by unfold B; omega) (by unfold B; omega)
  have info : B 48 (location w) := bound (p:=24) (by unfold B; omega) lengthsFit
  have header : B 96 (Nat.pair cmd (location w)) :=
    bound (p:=48) (grow (p:=24) small (by decide)) info
  exact bound (p:=512) (grow header (by decide)) (dataWidth 8 le_rfl _ valid)

private theorem writeCell {k x : Nat} (h : enough k) (hx : B 1024 x)
    (w : Window) (valid : Alphabet w) (head : w.pos < 256) (symbol : Fin 4)
    (pos : Hit k index x) (coord : Scalar.value index x = w.pos) (value : Scalar.value snd x = data w) :
    Hit k (comp (Roadmap45.IndexedTapeBlock.writeDigit 8) (pair (pair index (lit symbol.val)) snd)) x := by
  have packed : Hit k (pair (pair index (lit symbol.val)) snd) x :=
    both (both pos (simple h hx symbol.val (symbol.isLt.le.trans (by decide)))) (s (big h hx))
  apply chain packed
  simp only [pair, lit, coord, value]
  exact writeHit h 8 0 w.pos symbol.val (by decide) (Nat.zero_le _) head symbol.isLt (fun i => (w.read i).val) valid

private theorem headers {k x : Nat} (full : x < k) : Hit k destination x ∧ Hit k index x := by
  have one := f full
  have second := (Nat.unpair_left_le _).trans_lt full
  have sub := chain one (f second)
  have its := chain one (s second)
  have left := (Nat.unpair_left_le _).trans_lt second
  have right := (Nat.unpair_right_le _).trans_lt second
  exact ⟨chain sub (f left), chain its (f right)⟩

theorem updateHit {k : Nat} (h : 2^2049 < k) (q op : Nat)
    (small : Nat.pair q op < 2^24) (w : Window) (inv : w.Invariant)
    (size : w.cells.size = 256) (valid : Alphabet w) (head : w.pos < 256)
    (symbol : Fin 4) (dir : Direction) :
    Hit k (update symbol dir) (prepared (Nat.pair q op) w) := by
  let x := prepared (Nat.pair q op) w
  have hx : B 1024 x := preparedBound _ small w inv size valid
  have full := big h.le hx
  obtain ⟨dest,pos⟩ := headers full
  have coord : Scalar.value index x = w.pos := by simp only [x,index,prepared,location,comp,fst,snd,Nat.unpair_pair]
  have lens : Scalar.value lengths x = Nat.pair w.leftLen w.rightLen := by
    simp only [x,lengths,prepared,location,comp,fst,snd,Nat.unpair_pair]
  have put := writeCell h.le hx w valid head symbol pos coord (by simp only [x,snd,prepared,Nat.unpair_pair])
  have place := placeInfo h hx w coord lens inv size dir
  unfold update
  exact both (both (both (simple h.le hx 0 (by decide)) dest) place) put

theorem moveHit {k : Nat} (h : 2^2049 < k) (q op : Nat)
    (small : Nat.pair q op < 2^24) (w : Window) (inv : w.Invariant)
    (size : w.cells.size = 256) (valid : Alphabet w)
    (symbol : Fin 4) (dir : Direction) :
    Hit k (move symbol dir) (prepared (Nat.pair q op) w) := by
  let x := prepared (Nat.pair q op) w
  have hx : B 1024 x := preparedBound _ small w inv size valid
  have pos := (headers (big h.le hx)).2
  have coord : Scalar.value index x = w.pos := by simp only [x,index,prepared,location,comp,fst,snd,Nat.unpair_pair]
  have room := inv.1.2
  have check := cutoff h.le hx index pos 256 (by rw [coord]; omega) (by decide)
  have test : Hit k (comp lessFlag (pair index (constant 256))) x := check.1
  have safe : Hit k (choose (comp lessFlag (pair index (constant 256))) (lit (stop 3)) (update symbol dir)) x := by
    refine shortcut h hx _ _ test ?_ _ (by decide) ?_
    · change B 512 (Scalar.value (leftOf index 256) x)
      rw [check.2]
      unfold B; split <;> decide
    · intro nonzero
      change Scalar.value (leftOf index 256) x ≠ 0 at nonzero
      rw [check.2, coord] at nonzero
      exact updateHit h q op small w inv size valid (by split at nonzero <;> omega) symbol dir
  cases dir with
  | stay => exact safe
  | right => exact safe
  | left => exact shortcut h hx _ _ pos (by rw [coord]; unfold B; omega) _ (by decide) (fun _ => safe)

private theorem finalInstruction {k x : Nat} (h : enough k) (hx : B 1024 x) (op : Nat)
    (halted : ¬ op < 12) :
    Hit k (operation op) x := by
  unfold operation
  rw [ite_eq_right halted]
  split
  · have within : Nat.pair (if op = 13 then 5 else 4) 0 ≤ 2^24 := by split <;> decide
    have full := big h hx
    exact both (both (simple h hx _ within) (chain (f full) (s ((Nat.unpair_left_le _).trans_lt full)))) (s full)
  · exact simple h hx _ (by split <;> decide)

private theorem opcodeHit {k x : Nat} (full : x < k) : Hit k opcode x := by
  have outer := f full
  have inner := (Nat.unpair_left_le _).trans_lt full
  have header := chain outer (f inner)
  have key := (Nat.unpair_left_le _).trans_lt inner
  exact chain header (s key)

theorem executeHit {k : Nat} (h : 2^2049+5 ≤ k) (q op : Nat)
    (small : Nat.pair q op < 2^24) (w : Window) (inv : w.Invariant)
    (size : w.cells.size = 256) (valid : Alphabet w) (inside : op < 16) :
    Hit k execute (prepared (Nat.pair q op) w) := by
  let x := prepared (Nat.pair q op) w
  have hx : B 1024 x := preparedBound _ small w inv size valid


  have input : Hit (2^2049) opcode x := opcodeHit (big (k:=2^2049) le_rfl hx)
  have indexVal : Scalar.value opcode x = op := by
    simp only [x,opcode,instruction,comp,prepared,fst,snd,Nat.unpair_pair]
  have leaf : Hit (2^2049+1) (operation op) x := by
    by_cases live : op < 12
    · unfold operation
      rw [ite_eq_left live]
      exact moveHit (by omega) q op small w inv size valid _ _
    · exact finalInstruction (by unfold enough; omega) hx op live
  unfold execute
  apply selectHit (d:=4) (by omega) hx 0 opcode operation (by decide) input (Nat.zero_le _)
  · rw [indexVal]; exact inside
  · rw [indexVal]
    exact leaf

#print axioms executeHit
end Roadmap45.IndexedWindow.Bounded
