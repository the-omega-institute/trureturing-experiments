import BoundedStep
import SplitExecute
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.Bounded

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.P4Radix.LoadCheck
open Roadmap45.RandomAccessTape (Window)
open private Scalar Scalar.value fst snd lit comp pair choose
  from D5.S0.Rewriting.TypedSKRunCode
open private constant from SharedROM
open private lessFlag from PairBoundaryCode
open private leftOf from IndexedTapeBlock
open private select from WideMove03
open private headers opcodeHit from BoundedMove
open private header_move_exact from SplitExecute

private theorem locBound (w : Window) (inv : w.Invariant) (size : w.cells.size = 256) :
    B 48 (location w) := by
  have fit := inv.1
  unfold Window.Fits at fit
  have lengths : B 24 (Nat.pair w.leftLen w.rightLen) :=
    bound (p:=12) (by unfold B; omega) (by unfold B; omega)
  exact bound (p:=24) (by unfold B; omega) lengths

private theorem headerBound {q tagValue : Nat} (small : B 24 q) (tagSmall : B 24 tagValue)
    (w : Window) (inv : w.Invariant) (size : w.cells.size = 256) :
    B 96 (Nat.pair (Nat.pair tagValue q) (location w)) :=
  bound (bound tagSmall small) (locBound w inv size)

def stripped (cmd : Nat) (w : Window) : Nat :=
  Nat.pair (Nat.pair cmd (location w)) 0

private theorem strippedBound (cmd : Nat) (small : B 24 cmd) (w : Window)
    (inv : w.Invariant) (size : w.cells.size = 256) : B 1024 (stripped cmd w) := by
  have info : B 96 (Nat.pair cmd (location w)) :=
    bound (grow small (by decide)) (locBound w inv size)
  exact bound (p:=512) (grow info (by decide)) (by unfold B; decide)

private theorem headerMoveHit {k : Nat} (h : 2^2049 < k) (cmd : Nat)
    (small : B 24 cmd) (w : Window) (inv : w.Invariant) (size : w.cells.size = 256)
    (symbol : Fin 4) (dir : Direction) : Hit k (headerMove symbol dir) (stripped cmd w) := by
  let x := stripped cmd w
  have hx := strippedBound cmd small w inv size
  have full : x < k := big h.le hx
  obtain ⟨dest,pos⟩ := headers full
  have coord : Scalar.value index x = w.pos := by
    simp only [x, stripped, index, location, comp, fst, snd, Nat.unpair_pair]
  have lens : Scalar.value lengths x = Nat.pair w.leftLen w.rightLen := by
    simp only [x, stripped, lengths, location, comp, fst, snd, Nat.unpair_pair]
  have place := placeInfo h hx w coord lens inv size dir
  have front := both (both (simple h.le hx 0 (by decide)) dest) place
  have written := both front (fixed h.le hx (n:=symbol.val+1) (by have := symbol.isLt; omega))
  have fits := inv.1.2
  have test := cutoff h.le hx index pos 256 (by rw [coord]; omega) (by decide)
  have ready : Hit k
      (choose (comp lessFlag (pair index (constant 256)))
        (lit (Nat.pair (stop 3).unpair.1 0))
        (pair (pair (pair (lit 0) destination) (nextLocation dir)) (constant (symbol.val+1)))) x := by
    refine shortcut h hx _ _ test.1 ?_ _ (by simp only [stop, Nat.unpair_pair]; decide) (fun _ => written)
    · change B 512 (Scalar.value (leftOf index 256) x)
      rw [test.2]
      unfold B
      split <;> decide
  have positionBound : B 512 (Scalar.value index x) := by
    rw [coord]
    unfold B
    omega
  cases dir with
  | stay => exact ready
  | right => exact ready
  | left => exact shortcut h hx _ _ pos positionBound _ (by simp only [stop, Nat.unpair_pair]; decide) (fun _ => ready)

private theorem headerActionHit {k : Nat} (h : 2^2049 < k) (q op : Nat)
    (small : B 24 (Nat.pair q op)) (w : Window) (inv : w.Invariant)
    (size : w.cells.size = 256) :
    Hit k (headerAction op) (stripped (Nat.pair q op) w) := by
  by_cases active : op < 12
  · unfold headerAction
    rw [ite_eq_left active]
    exact headerMoveHit h _ small w inv size _ _
  · let x := stripped (Nat.pair q op) w
    have hx := strippedBound _ small w inv size
    have full : x < k := big h.le hx
    unfold headerAction
    rw [ite_eq_right active]
    split
    · have within : Nat.pair (if op = 13 then 5 else 4) 0 ≤ 2^24 := by split <;> decide
      exact both (both (simple h.le hx _ within)
        (chain (f full) (s ((Nat.unpair_left_le _).trans_lt full)))) (simple h.le hx 5 (by decide))
    · exact simple h.le hx _ (by split <;> simp only [stop, Nat.unpair_pair] <;> decide)

theorem selectHeaderHit {k : Nat} (h : 2^2049+5 ≤ k) (q op : Nat)
    (small : B 24 (Nat.pair q op)) (w : Window) (inv : w.Invariant)
    (size : w.cells.size = 256) (alphabet : Alphabet w) (inside : op < 16) :
    Hit k selectHeader (prepared (Nat.pair q op) w) := by
  have raw := preparedBound _ small w inv size alphabet
  have fuel : enough k := by unfold enough; omega
  have packed := both (f (big fuel raw)) (simple fuel raw 0 (by decide))
  unfold selectHeader
  apply chain packed
  simp only [prepared, pair, fst, lit, Nat.unpair_pair]
  change Hit k (select 4 0 opcode headerAction) (stripped (Nat.pair q op) w)
  have hx := strippedBound _ small w inv size
  have value : Scalar.value opcode (stripped (Nat.pair q op) w) = op := by
    simp only [opcode, instruction, stripped, comp, fst, snd, Nat.unpair_pair]
  apply selectHit (d:=4) (by omega) hx 0 opcode headerAction (by decide)
    (opcodeHit (big (k:=2^2049) le_rfl hx)) (Nat.zero_le _)
  · rw [value]
    exact inside
  · rw [value]
    exact headerActionHit (by omega) q op small w inv size

/-- Splitting keeps the wide tape out of the opcode tree. Only a move with
room may request a write, at the old window head. -/
structure HeaderReady (w : Window) (header : Nat) : Prop where
  fit : B 192 header
  action : header.unpair.2 = 0 ∨ header.unpair.2 = 5 ∨
    (header.unpair.2 ≤ 4 ∧ w.pos < 256)

theorem selectedHeaderReady (q op : Nat) (small : B 24 (Nat.pair q op))
    (w : Window) (inv : w.Invariant) (size : w.cells.size = 256) (inside : op < 16) :
    HeaderReady w (Scalar.value selectHeader (prepared (Nat.pair q op) w)) := by
  rw [selected_header q op w inside]
  change HeaderReady w (Scalar.value (headerAction op) (stripped (Nat.pair q op) w))
  by_cases live : op < 12
  · let sym : Fin 4 := ⟨op%4, Nat.mod_lt _ (by decide)⟩
    let dir := if op < 4 then Direction.stay else if op < 8 then Direction.left else Direction.right
    have act : headerAction op = headerMove sym dir := by simp [headerAction, live, sym, dir]
    rw [act, stripped, header_move_exact q op w sym dir size]
    by_cases room : w.Room dir
    · rw [ite_eq_left room]
      have next := Window.move_invariant w sym dir inv room
      have nextSize := (Window.capacity_exact w sym dir).trans size
      have qSmall : B 24 q := by simpa only [Nat.unpair_pair] using leftB small
      have mark : B 96 (sym.val+1) := by unfold B; have := sym.isLt; omega
      constructor
      · exact bound (headerBound qSmall (by unfold B; decide) _ next nextSize) mark
      · rw [Nat.unpair_pair]
        apply Or.inr ∘ Or.inr
        constructor
        · exact sym.isLt
        · have head : w.pos < w.cells.size := by
            cases hd : dir <;> rw [hd] at room <;> simp only [Window.Room] at room
            · exact room
            · exact room.2
            · exact room
          rwa [size] at head
    · rw [ite_eq_right room]
      exact ⟨by simp only [B, stop, Nat.unpair_pair]; decide, Or.inl (by simp only [Nat.unpair_pair])⟩
  · unfold headerAction
    rw [ite_eq_right live]
    split
    · have tagSmall : B 24 (if op = 13 then 5 else 4) := by unfold B; split <;> decide
      simp only [stripped, comp, pair, fst, snd, lit, Nat.unpair_pair]
      refine ⟨bound (headerBound (by unfold B; decide) tagSmall w inv size) (by unfold B; decide), ?_⟩
      rw [Nat.unpair_pair]
      exact Or.inr (Or.inl rfl)
    · split <;> exact ⟨by simp only [B, lit, stop, Nat.unpair_pair]; decide, Or.inl (by simp only [lit, Nat.unpair_pair])⟩

#print axioms selectHeaderHit
#print axioms selectedHeaderReady
end Roadmap45.IndexedWindow.Bounded
