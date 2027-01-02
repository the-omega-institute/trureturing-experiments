import SplitHeaderHit

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.Bounded

open D5.S0.Rewriting.P4Radix.LoadCheck
open Roadmap45.RandomAccessTape (Window)
open Roadmap45.IndexedTapeBlock (writeDigit)
open private Scalar Scalar.value fst snd lit comp pair pred choose
  from D5.S0.Rewriting.TypedSKRunCode
open private branch from Branch06
open private headers projection from BoundedMove
open private lessFlag lessFlag_value from PairBoundaryCode
attribute [local irreducible] selectHeader payload splitExecute writeDigit data

private theorem trackWidth (w : Window) (alphabet : Alphabet w) : B 512 (data w) := by
  unfold data
  exact dataWidth 8 le_rfl (fun i => (w.read i).val) alphabet

private theorem bodyBound (header : Nat) (w : Window) (ready : HeaderReady w header)
    (inv : w.Invariant) (size : w.cells.size = 256) (alphabet : Alphabet w) :
    B 1024 (Nat.pair (Nat.pair header w.pos) (data w)) := by
  have pos : B 192 w.pos := by
    have fit := inv.1.2
    unfold B
    omega
  have pairFit : B 384 (Nat.pair header w.pos) := bound (p:=192) ready.fit pos
  exact bound (p:=512) (grow pairFit (by decide)) (trackWidth w alphabet)

private theorem keepOrWrite {k x : Nat} (h : 2^2049 < k) (hx : B 1024 x)
    (guard setter : Scalar) (tested : Hit k guard x) (flag : B 512 (Scalar.value guard x))
    (wide : B 512 (Scalar.value snd x))
    (write : Scalar.value guard x ≠ 0 → Hit k setter x) :
    Hit k (choose guard snd setter) x := by
  have pre : Nat.pair x (Nat.pair 0 (Scalar.value snd x)) < k := by
    have paired : B 1024 (Nat.pair 0 (Scalar.value snd x)) :=
      bound (by unfold B; decide) wide
    exact ok (bound hx paired) (cap h.le 2048 (by decide))
  exact branch h.le hx tested flag (s (big h.le hx)) (s (low h.le hx)) (fun _ => pre) write

private theorem setPayload {k header : Nat} (h : enough k) (w : Window)
    (valid : Alphabet w) (room : w.pos < 256) (digit : header.unpair.2-1 < 4)
    (actionSmall : header.unpair.2 ≤ 256)
    (hx : B 1024 (Nat.pair (Nat.pair header w.pos) (data w))) :
    let x := Nat.pair (Nat.pair header w.pos) (data w)
    let action := comp snd (comp fst fst)
    let address := comp snd fst
    Hit k (comp (writeDigit 8) (pair (pair address (comp pred action)) snd)) x := by
  intro x action address
  have full := big h hx
  have leftBelow := (Nat.unpair_left_le x).trans_lt full
  have innerBelow := (Nat.unpair_left_le x.unpair.1).trans_lt leftBelow
  have atHead : Hit k address x := chain (f full) (s leftBelow)
  have marker : Hit k action x := chain (chain (f full) (f leftBelow)) (s innerBelow)
  have predHit : Hit k (comp pred action) x := by
    apply (projection h hx action marker ?_).2
    simpa only [action, x, comp, fst, snd, Nat.unpair_pair] using actionSmall
  apply chain (both (both atHead predHit) (s full))
  simp only [pair, address, action, comp, pred, x, fst, snd, Nat.unpair_pair]
  unfold writeDigit data
  exact writeHit h 8 0 w.pos (header.unpair.2-1) (by decide) (Nat.zero_le _) room digit _ valid

private theorem payloadHit {k : Nat} (h : 2^2049 < k) (header : Nat)
    (w : Window) (ready : HeaderReady w header) (inv : w.Invariant)
    (size : w.cells.size = 256) (alphabet : Alphabet w) :
    Hit k payload (Nat.pair (Nat.pair header w.pos) (data w)) := by
  let x := Nat.pair (Nat.pair header w.pos) (data w)
  let action := comp snd (comp fst fst)
  let address := comp snd fst
  let setter := comp (writeDigit 8) (pair (pair address (comp pred action)) snd)
  let keep := comp lessFlag (pair action (lit 5))
  have hx : B 1024 x := bodyBound header w ready inv size alphabet
  have full := big h.le hx
  have leftBelow := (Nat.unpair_left_le x).trans_lt full
  have innerBelow := (Nat.unpair_left_le x.unpair.1).trans_lt leftBelow
  have marker : Hit k action x := chain (chain (f full) (f leftBelow)) (s innerBelow)
  have mark : Scalar.value action x = header.unpair.2 := by
    simp only [action, x, comp, fst, snd, Nat.unpair_pair]
  have maxAction : header.unpair.2 ≤ 5 := by
    rcases ready.action with z | five | ⟨small,_⟩ <;> omega
  have flag : B 512 (Scalar.value action x) := by rw [mark]; unfold B; omega
  have keepHit : Hit k keep x := by
    apply chain (both marker (simple h.le hx 5 (by decide)))
    simp only [pair, lit, mark]
    exact lessHit h.le (by omega) (by decide)
  have keepVal : Scalar.value keep x = (if header.unpair.2 < 5 then 1 else 0) := by
    simp only [keep, comp, pair, lit, mark, lessFlag_value]
  have keepFlag : B 512 (Scalar.value keep x) := by rw [keepVal]; unfold B; split <;> decide
  have track : B 512 (Scalar.value snd x) := by
    simp only [x, snd, Nat.unpair_pair]
    exact trackWidth w alphabet
  unfold payload
  change Hit k (choose action (lit 0) (choose keep snd setter)) x
  refine shortcut h hx _ _ marker flag 0 (by decide) (fun nonzero =>
    keepOrWrite h hx keep setter keepHit keepFlag track (fun writing => ?_))
  rw [mark] at nonzero
  rw [keepVal] at writing
  have below : header.unpair.2 < 5 := by split at writing <;> omega
  have room : w.pos < 256 := by
    rcases ready.action with z | five | ⟨_,room⟩
    · exact (nonzero z).elim
    · omega
    · exact room
  exact setPayload h.le w alphabet room (by omega) (by omega) hx

private theorem outerHit {k x : Nat} (full : x < k) : Hit k (comp fst (comp fst fst)) x := by
  have mid := (Nat.unpair_left_le _).trans_lt full
  have contained := (Nat.unpair_left_le _).trans_lt mid
  exact chain (chain (f full) (f mid)) (f contained)

theorem splitExecuteHit {k : Nat} (h : 2^2049+5 ≤ k) (q op : Nat)
    (small : B 24 (Nat.pair q op)) (w : Window) (inv : w.Invariant)
    (size : w.cells.size = 256) (alphabet : Alphabet w) (inside : op < 16) :
    Hit k splitExecute (prepared (Nat.pair q op) w) := by
  let x := prepared (Nat.pair q op) w
  let header := Scalar.value selectHeader x
  let prepare := pair (pair selectHeader index) snd
  have ready : HeaderReady w header := selectedHeaderReady q op small w inv size inside
  have enough : Bounded.enough k := by unfold Bounded.enough; omega
  have full : x < k := big enough (preparedBound _ small w inv size alphabet)
  have next : Hit k prepare x :=
    both (both (selectHeaderHit h q op small w inv size alphabet inside) (headers full).2) (s full)
  have coord : Scalar.value index x = w.pos := by
    simp only [x, index, prepared, location, comp, fst, snd, Nat.unpair_pair]
  have track : Scalar.value snd x = data w := by simp only [x, prepared, snd, Nat.unpair_pair]
  have eq : Scalar.value prepare x = Nat.pair (Nat.pair header w.pos) (data w) := by
    simp only [prepare, pair]
    change Nat.pair (Nat.pair header (Scalar.value index x)) (Scalar.value snd x) = _
    rw [coord, track]
  unfold splitExecute
  change Hit k (comp (pair (comp fst (comp fst fst)) payload) prepare) x
  apply chain next
  rw [eq]
  exact both (outerHit (big enough (bodyBound header w ready inv size alphabet)))
    (payloadHit (by omega) header w ready inv size alphabet)

#print axioms splitExecuteHit
end Roadmap45.IndexedWindow.Bounded
