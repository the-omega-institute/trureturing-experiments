import ReportLoop
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Rewriting
open TypedSK (Ty)
open P4Radix.LoadCheck (B Hit f s i chain both constHit idHit)
open P4PreparedEliminationRoot (Γ A C raw)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open private Scalar Scalar.value fst snd lit arg inc comp pair dispatch dispatch_value repeatStep
  from D5.S0.Rewriting.TypedSKRunCode
open private memberState head tail matched checkMember remainder nextList sameHead membership
  check_hit check_nil check_cons member_stable member_empty from FormulaContextMask
open private equalFlag equalFlag_value from PairBoundaryCode
open private cons from TypeFieldSequence

local notation "V" => P4PreparedEliminationRoot.B

private theorem equality_at {k a b : Nat} (h : 2^4095 ≤ k)
    (ha : a ≤ 37) (hb : b ≤ 37) : Hit k equalFlag (Nat.pair a b) := by
  have fit : B 1024 (Nat.pair a b) := P4Radix.LoadCheck.bound (p:=512)
    (by unfold B; omega) (by unfold B; omega)
  have full : Nat.pair a b < k := P4Radix.LoadCheck.ok fit (by omega)
  have plus : Nat.pair a b + 1 < k := by unfold B at fit; omega
  have test := chain (i full) (f plus)
  have size : B 512 (Scalar.value (comp fst inc) (Nat.pair a b)) := by
    simp only [comp, fst, inc, B]
    have bound := Nat.unpair_left_le (Nat.pair a b).succ
    have small := P4Radix.LoadCheck.bound (p:=128) (by unfold B; omega : B 128 a) (by unfold B; omega : B 128 b)
    unfold B at small
    rw [Nat.succ_eq_add_one] at bound ⊢
    omega
  exact IndexedWindow.Bounded.tinyChoice (by unfold IndexedWindow.Bounded.enough; omega) fit test size 1 0 le_rfl (by decide)

private theorem probe_step (k : Nat) (h : 2^4095 ≤ k) (needle : Ty) (rows : List Ty)
    (hit : Bool) (small : ast needle ≤ 37) (room : pack rows < 2^84)
    (remaining : ∀ a ∈ rows, ast a ≤ 37) :
    Hit k checkMember (memberState (ast needle) rows hit) := by
  let x := memberState (ast needle) rows hit
  have xSize : B 900 x := by
    apply P4Radix.LoadCheck.bound (p:=450) (by unfold B; omega)
    exact P4Radix.LoadCheck.bound (p:=225) (by unfold B; omega)
      (by unfold B; cases hit <;> decide)
  have fit : B 1024 x := P4Radix.LoadCheck.grow xSize (by decide)
  have full : x < k := P4Radix.LoadCheck.ok fit (by omega)
  have right := (Nat.unpair_right_le x).trans_lt full
  have selected : Hit k matched x := chain (s full) (s right)
  have left := (Nat.unpair_left_le x.unpair.2).trans_lt right
  have list : Hit k remainder x := chain (s full) (f right)
  have flag : B 512 (Scalar.value matched x) := by
    simp only [x, memberState, matched, comp, snd, Nat.unpair_pair, B]
    cases hit <;> decide
  apply dispatch_at h fit selected flag
  · intro active
    have zero : hit = false := by
      simp only [x, memberState, matched, comp, snd, Nat.unpair_pair] at active
      cases hit <;> simp at active ⊢
    subst hit
    have count : B 512 (Scalar.value remainder x) := by
      simp only [x, memberState, remainder, comp, fst, snd, Nat.unpair_pair, B]
      omega
    refine ⟨dispatch_at h fit list count (fun _ => ⟨idHit full,xSize⟩) ?_, ?_⟩
    · intro nonempty
      cases rows with
      | nil => simp [x, memberState, remainder, comp, fst, snd, pack] at nonempty
      | cons a rows =>
        have aSize := remaining a (by simp)
        have tailFit : pack rows < 2^84 :=
          (Nat.right_le_pair (ast a) (pack rows)).trans_lt
            ((Nat.right_le_pair 1 (Nat.pair (ast a) (pack rows))).trans_lt room)
        have inner : Scalar.value (comp snd arg) (Scalar.value remainder x) < k := by
          simp only [comp, arg, id_eq, snd, remainder, fst]
          exact (Nat.unpair_right_le x.unpair.2.unpair.1).trans_lt left
        have read : Hit k (comp snd arg) (Scalar.value remainder x) :=
          chain (idHit left) (s left)
        have readHead : Hit k (comp head remainder) x := by
          apply chain list
          apply chain read
          exact f inner
        have getTail : Hit k nextList x := by
          apply chain list
          apply chain read
          exact s inner
        have eq : Hit k sameHead x := by
          apply chain (both (f full) readHead)
          simp only [x, memberState, remainder, comp, head, pair, fst, snd, arg, id_eq,
            Nat.unpair_pair, pack, cons]
          exact equality_at h small aSize
        refine ⟨both (f full) (both getTail eq), ?_⟩
        simp only [pair, nextList, sameHead, x, memberState, remainder, comp, head, tail,
          fst, snd, arg, id_eq, Nat.unpair_pair, pack, cons, equalFlag_value]
        apply P4Radix.LoadCheck.bound (p:=450) (by unfold B; omega)
        exact P4Radix.LoadCheck.bound (p:=225) (by unfold B; omega)
          (by unfold B; split <;> decide)
    · rw [dispatch_value]
      by_cases zero : Scalar.value remainder x = 0
      · rw [ite_eq_left zero]
        exact xSize
      · rw [ite_eq_right zero]
        cases rows with
        | nil => simp [x, memberState, remainder, comp, fst, snd, pack] at zero
        | cons a rows =>
          have tailFit : pack rows < 2^84 :=
            (Nat.right_le_pair (ast a) (pack rows)).trans_lt
              ((Nat.right_le_pair 1 (Nat.pair (ast a) (pack rows))).trans_lt room)
          simp only [pair, nextList, sameHead, x, memberState, remainder, comp, head, tail,
            fst, snd, arg, id_eq, Nat.unpair_pair, pack, cons, equalFlag_value]
          apply P4Radix.LoadCheck.bound (p:=450) (by unfold B; omega)
          exact P4Radix.LoadCheck.bound (p:=225) (by unfold B; omega)
            (by unfold B; split <;> decide)
  · exact fun _ => ⟨idHit full,xSize⟩

private theorem member_state_size (needle : Ty) (rows : List Ty)
    (hit : Bool) (small : ast needle ≤ 37) (room : pack rows < 2^84) :
    B 900 (memberState (ast needle) rows hit) := by
  apply P4Radix.LoadCheck.bound (p:=450) (by unfold B; omega)
  exact P4Radix.LoadCheck.bound (p:=225) (by unfold B; omega)
    (by unfold B; cases hit <;> decide)

private theorem member_frontier (needle : Ty) (_small : ast needle ≤ 37) (j : Nat) :
    ∃ tail hit, ((Scalar.value checkMember)^[j]) (memberState (ast needle) Γ false) =
      memberState (ast needle) tail hit ∧ pack tail < 2^84 ∧
      ∀ t ∈ tail, ast t ≤ 37 := by
  induction j with
  | zero =>
    refine ⟨Γ, false, rfl, by decide +kernel, ?_⟩
    intro t ht
    simp only [Γ, List.mem_cons, List.not_mem_nil, or_false] at ht
    rcases ht with rfl | rfl <;> decide +kernel
  | succ j ih =>
    obtain ⟨rest,hit,eq,room,remaining⟩ := ih
    rw [Function.iterate_succ_apply', eq]
    cases hit with
    | true => exact ⟨rest,true,check_hit _ _,room,remaining⟩
    | false =>
      cases rest with
      | nil => exact ⟨[],false,check_nil _,room,remaining⟩
      | cons a tail =>
        refine ⟨tail,decide (needle = a), check_cons _ _ _, ?_, ?_⟩
        · exact (Nat.right_le_pair (ast a) (pack tail)).trans_lt
            ((Nat.right_le_pair 1 (Nat.pair (ast a) (pack tail))).trans_lt room)
        · exact fun t ht => remaining t (List.mem_cons_of_mem a ht)

private theorem two_right {x k : Nat} (fit : x < k) : Hit k (comp snd snd) x := by
  have right : Scalar.value snd x < k := (Nat.unpair_right_le x).trans_lt fit
  exact chain (s fit) (s right)

theorem membership_at (k : Nat) (h : 2^4095 + 75 ≤ k)
    (needle : Ty) (small : ast needle ≤ 37) :
    Hit k membership (Nat.pair (ast needle) (Nat.pair (pack Γ) 75)) := by
  let x := Nat.pair (ast needle) (Nat.pair (pack Γ) 75)
  have filled : B 900 x := by
    apply P4Radix.LoadCheck.bound (p:=450) (by unfold B; omega)
    exact P4Radix.LoadCheck.bound (p:=225) (by unfold B; decide +kernel) (by unfold B; decide)
  have full : x < k := P4Radix.LoadCheck.ok filled (by omega)
  have right := (Nat.unpair_right_le x).trans_lt full
  have build := both (both (f full) (both (chain (s full) (f right))
    (constHit full (show 0 < k by omega)))) (chain (s full) (s right))
  have headSize : pack Γ < 2^84 := by decide +kernel
  have initial : B 900 (memberState (ast needle) Γ false) :=
    member_state_size _ _ _ small headSize
  have complete := loop_at _ 75 k (2^4095) checkMember initial le_rfl le_rfl h
    (fun j _ => by
      obtain ⟨tail,hit,eq,room,remaining⟩ := member_frontier needle small j
      rw [eq]
      exact probe_step _ le_rfl _ _ _ small room remaining)
    (fun j _ => by
      obtain ⟨tail,hit,eq,room,_⟩ := member_frontier needle small j
      rw [eq]
      exact member_state_size _ _ _ small room)
  have final := member_frontier needle small 75
  have smallFinal : B 900 (((Scalar.value checkMember)^[75]) (memberState (ast needle) Γ false)) := by
    obtain ⟨tail,hit,eq,room,_⟩ := final
    rw [eq]
    exact member_state_size _ _ _ small room
  have finished := P4Radix.LoadCheck.ok smallFinal (by omega : 2^900 ≤ k)
  apply chain
  · apply chain build
    simp only [x, pair, comp, fst, snd, lit, Nat.unpair_pair]
    exact complete
  · simp only [comp, pair, repeatStep, fst, snd, lit, Nat.unpair_pair]
    exact two_right finished

#print axioms membership_at
end Roadmap45.ReportRoute
