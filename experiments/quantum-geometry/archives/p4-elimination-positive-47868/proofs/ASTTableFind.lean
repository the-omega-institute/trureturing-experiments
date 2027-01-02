import ASTStackCapacity

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ASTTableCapacity

open Nat.Partrec (Code)
open D5.S0.Rewriting D5.S0.Rewriting.P4Radix P4Radix.LoadCheck
open Roadmap45.IndexedWindow.Bounded (enough big tinyChoice)
open Roadmap45.ReportRoute (loop_at)
open private Scalar Scalar.code Scalar.value fst snd lit inc comp pair arg choose repeatStep
  from D5.S0.Rewriting.TypedSKRunCode
open private branch from Branch06
open private equalFlag equalFlag_value from PairBoundaryCode
open private D5.S0.Rewriting.P4FormulaIndex.chain D5.S0.Rewriting.P4FormulaIndex.step
  D5.S0.Rewriting.P4FormulaIndex.start D5.S0.Rewriting.P4FormulaIndex.find from DynamicFormulaIndex
open private cursor queue progress currentPosition matchedPosition matchHead nextPosition
  remember advance lengthArg step_cons step_found from DynamicFormulaIndex
open private equality_at from ReportMember

local notation "baseFuel" => (2^4095)
local notation "visitCap" => (2^4095+16)

private theorem chooseSmall {k x : Nat} {p a b : Scalar}
    (h : 2^2049 < k) (hx : B 256 x)
    (test : Hit k p x) (flag : B 512 (Scalar.value p x))
    (base : Hit k a x) (old : Hit (k-1) a x) (baseBound : B 256 (Scalar.value a x))
    (next : Scalar.value p x ≠ 0 → Hit k b x) : Hit k (choose p a b) x := by
  have E : enough k := h.le
  refine branch E (grow hx (by decide)) test flag base old ?_ next
  intro _
  have v : B 512 (Nat.pair 0 (Scalar.value a x)) := bound (b0 _) baseBound
  exact ok (bound (grow hx (by decide : 256 ≤ 512)) v) (by omega : 2^1024 ≤ k)

private theorem cursorRoom {q data pos hit : Nat} (hq : q ≤ 37) (hd : B 64 data)
    (hp : pos ≤ 8) (hh : hit ≤ 8) : B 256 (cursor q data pos hit) := by
  change B 256 (Nat.pair q (Nat.pair data (Nat.pair pos hit)))
  refine bound (p:=128) (hq.trans_lt (by decide)) ?_
  exact bound (p:=64) hd (by
    apply grow (p:=8) (q:=64) _ (by decide)
    exact bound (p:=4) (hp.trans_lt (by decide)) (hh.trans_lt (by decide)))

private theorem findArms {k q data pos hit : Nat} (h : 2^2049 ≤ k) (hq : q ≤ 37)
    (hd : B 64 data) (hp : pos ≤ 7) (hh : hit ≤ 8) :
    Hit k advance (cursor q data pos hit) ∧ Hit k remember (cursor q data pos hit) := by
  let x := cursor q data pos hit
  have room := cursorRoom hq hd (by omega : pos ≤ 8) hh
  have full := ok room (by omega : 2^256 ≤ k)
  have qHit : Hit k queue x := left (s full) (subR full)
  have prog : Hit k progress x := right (s full) (subR full)
  have posHit : Hit k currentPosition x := left prog (subR (subR full))
  have nxt : Hit k nextPosition x := chain posHit (i (subL (subR (subR full))))
  have z : Hit k (lit 0) x := constHit full (by omega)
  exact ⟨both (f full) (both (right qHit (subL (subR full))) (both nxt z)),
    both (f full) (both qHit (both posHit nxt))⟩

private theorem headFlag {k q data pos hit : Nat} (h : baseFuel-2 ≤ k)
    (room : B 256 (cursor q data pos hit)) (needle : q ≤ 37) (head : data.unpair.1 ≤ 37) :
    Hit k matchHead (cursor q data pos hit) := by
  let x := cursor q data pos hit
  have E : enough k := by unfold enough; omega
  have full := ok room (by omega : 2^256 ≤ k)
  have list : Hit k queue x := left (s full) (subR full)
  have ready := both (f full) (left list (subL (subR full)))
  have input : Scalar.value (pair fst (comp fst queue)) x = Nat.pair q data.unpair.1 := by
    simp only [pair, comp, fst, snd, queue, x, cursor, Nat.unpair_pair]
  have pairFits : B 1024 (Nat.pair q data.unpair.1) :=
    grow (bound (p:=32) (needle.trans_lt (by decide)) (head.trans_lt (by decide))) (by decide)
  have pairBelow := big E pairFits
  have next : Nat.pair q data.unpair.1 + 1 < k := by unfold B at pairFits; omega
  have flag : B 512 (Scalar.value (comp fst inc) (Nat.pair q data.unpair.1)) := by
    have b : Nat.pair q data.unpair.1 < 2^64 := bound (p:=32) (needle.trans_lt (by decide)) (head.trans_lt (by decide))
    change (Nat.pair q data.unpair.1+1).unpair.1 < 2^512
    have l := Nat.unpair_left_le (Nat.pair q data.unpair.1+1)
    omega
  have equality := tinyChoice E pairFits (chain (i pairBelow) (f next)) flag 1 0 le_rfl (by decide)
  exact chain ready (input.symm ▸ equality)

private theorem findCheck {k q data pos hit : Nat} (h : baseFuel-1 ≤ k)
    (hq : q ≤ 37) (hd : B 64 data) (hp : pos ≤ 7) (hitFit : hit ≤ 8) (head : data.unpair.1 ≤ 37) :
    Hit k (choose matchHead advance remember) (cursor q data pos hit) := by
  let x := cursor q data pos hit
  have room := cursorRoom hq hd (by omega : pos ≤ 8) hitFit
  have arms := findArms (k:=k) (by omega) hq hd hp hitFit
  have before := findArms (k:=k-1) (by omega) hq hd hp hitFit
  have cursorVal : Scalar.value advance x = cursor q data.unpair.2 (pos+1) 0 := by
    simp only [advance, pair, x, cursor, queue, progress, comp, fst, snd, nextPosition, currentPosition,
      inc, lit, Nat.unpair_pair]
  have out := cursorRoom hq (rightB hd) (show pos+1 ≤ 8 by omega) (show 0 ≤ 8 by decide)
  have flag : Scalar.value matchHead x = if q = data.unpair.1 then 1 else 0 := by
    simp only [matchHead, comp, pair, fst, snd, queue, x, cursor, Nat.unpair_pair, equalFlag_value]
  exact chooseSmall (by omega) room (headFlag (by omega) room hq head)
    (by rw [flag]; unfold B; split <;> decide) arms.1 before.1 (cursorVal.symm ▸ out) (fun _ => arms.2)

private theorem searchStep {q data pos hit : Nat}
    (hq : q ≤ 37) (hd : B 64 data) (hp : pos ≤ 7) (hitFit : hit ≤ 8) (head : data.unpair.1 ≤ 37) :
    Hit baseFuel D5.S0.Rewriting.P4FormulaIndex.step (cursor q data pos hit) := by
  let x := cursor q data pos hit
  have room := cursorRoom hq hd (by omega : pos ≤ 8) hitFit
  have current := findCheck (k:=baseFuel) (by omega) hq hd hp hitFit head
  have before := findCheck (k:=baseFuel-1) (by omega) hq hd hp hitFit head
  have full := ok room (by decide : 2^256 ≤ baseFuel)
  have flag : Hit baseFuel matchedPosition x := right (right (s full) (subR full)) (subR (subR full))
  have value : Scalar.value matchedPosition x = hit := by
    simp only [matchedPosition, progress, comp, snd, x, cursor, Nat.unpair_pair]
  have result : B 256 (Scalar.value (choose matchHead advance remember) x) := by
    simp only [choose, matchHead, advance, remember, pair, fst, snd, comp, lit, inc,
      cursor, x, currentPosition, nextPosition, progress, queue, Nat.unpair_pair, equalFlag_value]
    split <;> rename_i e
    · exact cursorRoom hq hd (by omega) (by omega)
    · exact cursorRoom hq (rightB hd) (by omega) (by decide)
  exact chooseSmall (by decide) room flag (value.symm ▸ hitFit.trans_lt (by decide))
    current before result (fun _ => idHit full)

private theorem tableSuffix (q : Nat) (rows : List Nat) (closed : ∀ a ∈ rows, a ≤ 37)
    (_length : rows.length ≤ 3) (room : B 64 (D5.S0.Rewriting.P4FormulaIndex.chain rows))
    (j : Nat) (jFit : j ≤ rows.length) :
    ∃ rest pos hit,
      ((Scalar.value D5.S0.Rewriting.P4FormulaIndex.step)^[j])
        (cursor q (D5.S0.Rewriting.P4FormulaIndex.chain rows) 0 0) =
        cursor q (D5.S0.Rewriting.P4FormulaIndex.chain rest) pos hit ∧
      (∀ a ∈ rest, a ≤ 37) ∧ B 64 (D5.S0.Rewriting.P4FormulaIndex.chain rest) ∧
      pos ≤ j ∧ hit ≤ j ∧ (hit = 0 → rest.length + j = rows.length) := by
  induction j with
  | zero =>
    exact ⟨rows,0,0,rfl,closed,room,le_rfl,le_rfl,fun _ => Nat.add_zero _⟩
  | succ j ih =>
    obtain ⟨rest,pos,hit,eq,valid,fit,pBound,hBound,no⟩ := ih (by omega)
    rw [Function.iterate_succ_apply', eq]
    by_cases found : hit = 0
    · have count := no found
      subst hit
      cases rest with
      | nil => simp at count; omega
      | cons a tail =>
        have zero := step_cons q a pos tail
        rw [zero]
        by_cases match' : a = q
        · rw [ite_eq_left match']
          exact ⟨a::tail,pos,pos+1,rfl,valid,fit,by omega,by omega,by omega⟩
        · rw [ite_eq_right match']
          have cut : ∀ y ∈ tail, y ≤ 37 := fun y hy => valid y (List.mem_cons_of_mem _ hy)
          have lengthEq : tail.length + (j+1) = rows.length := by simp only [List.length_cons] at count; omega
          exact ⟨tail,pos+1,0,rfl,cut,(by simpa only [D5.S0.Rewriting.P4FormulaIndex.chain, Nat.unpair_pair] using rightB fit),by omega,by omega,fun _ => lengthEq⟩
    · rw [step_found _ _ _ _ found]
      exact ⟨rest,pos,hit,rfl,valid,fit,by omega,by omega,fun h => False.elim (found h)⟩

private theorem readMatched {x : Nat} (fit : x < visitCap) : Hit visitCap matchedPosition x :=
  right (right (s fit) (subR fit)) (subR (subR fit))

private theorem finishFind {x seed n : Nat} {step pre : Scalar}
    (ready : Hit visitCap pre x) (args : Scalar.value pre x = Nat.pair seed n)
    (body : Hit visitCap (repeatStep step) (Nat.pair seed n))
    (out : B 256 (((Scalar.value step)^[n]) seed)) :
    Hit visitCap (comp matchedPosition (comp (repeatStep step) pre)) x := by
  have next := chain (a:=repeatStep step) ready (Eq.mpr (congrArg (Hit visitCap (repeatStep step)) args) body)
  have smaller : Scalar.value (comp (repeatStep step) pre) x < visitCap := by
    simp only [comp, args, repeatStep, Nat.unpair_pair]
    exact ok out (by decide)
  exact chain next (readMatched smaller)

theorem findAt (q : Nat) (hq : q ≤ 37) (xs : List Nat) (closed : ∀ a ∈ xs, a ≤ 37)
    (len : xs.length ≤ 3) (room : B 64 (D5.S0.Rewriting.P4FormulaIndex.chain xs)) :
    Hit visitCap D5.S0.Rewriting.P4FormulaIndex.find (Nat.pair q (P4FormulaIndex.pack xs)) := by
  let seed := cursor q (D5.S0.Rewriting.P4FormulaIndex.chain xs) 0 0
  let x := Nat.pair q (P4FormulaIndex.pack xs)
  have seedFit := cursorRoom hq room (show 0 ≤ 8 by decide) (show 0 ≤ 8 by decide)
  have packFit : B 128 (P4FormulaIndex.pack xs) := bound (len.trans_lt (by decide)) room
  have full : x < visitCap := ok (bound (p:=128) (hq.trans_lt (by decide)) packFit) (by decide : 2^256 ≤ visitCap)
  have z : Hit visitCap (lit 0) x := constHit full (by decide)
  have init : Hit visitCap D5.S0.Rewriting.P4FormulaIndex.start x :=
    both (f full) (both (right (s full) (subR full)) (both z z))
  have lenHit : Hit visitCap lengthArg x := left (s full) (subR full)
  have args : Scalar.value (pair D5.S0.Rewriting.P4FormulaIndex.start lengthArg) x = Nat.pair seed xs.length := by
    simp only [x, seed, cursor, D5.S0.Rewriting.P4FormulaIndex.start, lengthArg, P4FormulaIndex.pack,
      pair, fst, snd, lit, comp, Nat.unpair_pair]
  have run := loop_at seed xs.length visitCap baseFuel D5.S0.Rewriting.P4FormulaIndex.step
    (grow seedFit (by decide)) (by omega) le_rfl (by omega)
    (fun j hj => by
      obtain ⟨tail,pos,hit,eq,hcell,hd,hp,hh,_⟩ := tableSuffix q xs closed len room j (by omega)
      have root : (D5.S0.Rewriting.P4FormulaIndex.chain tail).unpair.1 ≤ 37 := by
        cases tail with
        | nil => decide
        | cons t ts => simpa only [D5.S0.Rewriting.P4FormulaIndex.chain, Nat.unpair_pair] using hcell t (by simp)
      rw [eq]
      exact searchStep hq hd (by omega) (by omega) root)
    (fun j hj => by
      obtain ⟨_,pos,hit,eq,_,hd,hp,hh,_⟩ := tableSuffix q xs closed len room j (by omega)
      rw [eq]
      exact grow (cursorRoom hq hd (by omega) (by omega)) (by decide : 256 ≤ 900))
  have output : B 256 (((Scalar.value D5.S0.Rewriting.P4FormulaIndex.step)^[xs.length]) seed) := by
    obtain ⟨_,pos,hit,eq,_,hd,hp,hh,_⟩ := tableSuffix q xs closed len room _ le_rfl
    rw [eq]
    exact cursorRoom hq hd (by omega) (by omega)
  exact finishFind (both init lenHit) args run output

#print axioms findAt
end Roadmap45.ASTTableCapacity
