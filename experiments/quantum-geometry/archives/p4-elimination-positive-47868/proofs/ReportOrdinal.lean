import ReportTypesAtCap
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute

open D5.S0.Rewriting
open P4Radix.LoadCheck (B Hit f s i chain both constHit idHit bound grow)
open P4PreparedEliminationRoot (Γ A C)
open TypeFieldSequence (pack)
open TypeFieldAST (ast)
open GuardBounds (cap)
open private Scalar Scalar.code Scalar.value fst snd arg comp pair lit inc repeatStep dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode
open private cursor remaining pos matchPos headAst tailRows same step scalar step_cons step_hit
  from FormulaOrdinal
open private equalFlag equalFlag_value from PairBoundaryCode
open private cons from TypeFieldSequence

local notation "V" => P4PreparedEliminationRoot.B
local notation "floorK" => (2 ^ 4095)

private theorem ordered_choice {p l r : Scalar} {x : Nat} (input : B 1024 x)
    (h : Hit floorK p x) (hp : B 512 (Scalar.value p x))
    (left : Hit floorK l x ∧ B 512 (Scalar.value l x))
    (right : Hit floorK r x ∧ B 512 (Scalar.value r x)) :
    Hit floorK (dispatch p l r) x ∧ B 512 (Scalar.value (dispatch p l r) x) := by
  refine ⟨IndexedWindow.Bounded.dispatchWide (by unfold IndexedWindow.Bounded.enough; decide)
    input h hp (fun _ => left) (fun _ => right),?_⟩
  rw [dispatch_value]
  split
  · exact left.2
  · exact right.2

private theorem both_small {x : Nat} {l r : Scalar}
    (left : Hit floorK l x ∧ B 128 (Scalar.value l x))
    (right : Hit floorK r x ∧ B 128 (Scalar.value r x)) :
    Hit floorK (pair l r) x ∧ B 256 (Scalar.value (pair l r) x) :=
  ⟨both left.1 right.1, bound left.2 right.2⟩

private theorem equality_flag (z : Nat) (size : B 256 z) : Hit floorK equalFlag z := by
  have fullZ : z < floorK := grow size (by decide)
  have plus : z+1 < floorK := by unfold B at size; omega
  have test : Hit floorK (comp fst inc) z := chain (i fullZ) (f plus)
  have flag : B 512 (Scalar.value (comp fst inc) z) := by
    simp only [B, comp, inc, fst]
    exact (Nat.unpair_left_le z.succ).trans_lt (by unfold B at size; omega)
  exact IndexedWindow.Bounded.tinyChoice (by unfold IndexedWindow.Bounded.enough; decide)
    (grow size (by decide)) test flag 1 0 le_rfl (by decide)

private theorem nest {x : Nat} {a b c d : Scalar}
    (aHit : Hit floorK a x ∧ B 128 (Scalar.value a x))
    (bHit : Hit floorK b x ∧ B 128 (Scalar.value b x))
    (cHit : Hit floorK c x ∧ B 64 (Scalar.value c x))
    (dHit : Hit floorK d x ∧ B 64 (Scalar.value d x)) :
    Hit floorK (pair a (pair b (pair c d))) x ∧ B 512 (Scalar.value (pair a (pair b (pair c d))) x) := by
  have tail : B 128 (Scalar.value (pair c d) x) := bound cHit.2 dHit.2
  have inner : B 256 (Scalar.value (pair b (pair c d)) x) := bound bHit.2 tail
  exact ⟨both aHit.1 (both bHit.1 (both cHit.1 dHit.1)), bound (grow aHit.2 (by decide)) inner⟩

private theorem visit (needle a : TypedSK.Ty) (rest : List TypedSK.Ty) (j flag : Nat)
    (hn : ast needle ≤ 37) (small : pack (a::rest) < 2^84) (offset : j ≤ 1) (result : flag ≤ 2) :
    Hit floorK step (cursor (ast needle) (a::rest) j flag) := by
  let x := cursor (ast needle) (a::rest) j flag
  have input : B 512 x := by
    apply bound (p:=256) (by unfold B; omega)
    exact bound (p:=128) (by unfold B; omega) (bound (p:=64) (by unfold B; omega) (by unfold B; omega))
  have full : x < floorK := grow input (by decide)
  have right := (Nat.unpair_right_le x).trans_lt full
  have slot := (Nat.unpair_right_le x.unpair.2).trans_lt right
  have check : Hit floorK matchPos x := chain (chain (s full) (s right)) (s slot)
  have checkSize : B 512 (Scalar.value matchPos x) := by
    simp only [x, cursor, matchPos, comp, snd, Nat.unpair_pair, B]
    omega
  have guard : Hit floorK remaining x := chain (s full) (f right)
  have guardSize : B 128 (Scalar.value remaining x) := by
    simp only [x, cursor, remaining, comp, fst, snd, Nat.unpair_pair, B]
    omega
  have id : Hit floorK arg x ∧ B 512 (Scalar.value arg x) := ⟨idHit full,input⟩
  apply IndexedWindow.Bounded.dispatchWide (by unfold IndexedWindow.Bounded.enough; decide)
    (P4Radix.LoadCheck.grow input (by decide)) check checkSize
  · intro _
    apply ordered_choice (grow input (by decide)) guard (grow guardSize (by decide)) id
    ·
      have tailSize : pack rest < 2^84 :=
        (Nat.right_le_pair (ast a) (pack rest)).trans_lt
          ((Nat.right_le_pair 1 (Nat.pair (ast a) (pack rest))).trans_lt small)
      have rightSize : Scalar.value remaining x < floorK := grow guardSize (by decide)
      have hidden : Scalar.value (comp snd remaining) x < floorK :=
        (Nat.unpair_right_le _).trans_lt rightSize
      have read : Hit floorK (comp snd remaining) x := chain guard (s rightSize)
      have head : Hit floorK headAst x := chain read (f hidden)
      have tail : Hit floorK tailRows x := chain read (s hidden)
      have comparison : Hit floorK same x := by
        apply chain (both (f full) head)
        have first : Scalar.value fst x ≤ 37 := by simp only [x, cursor, fst, Nat.unpair_pair]; exact hn
        have second : Scalar.value headAst x < 2^84 := by
          simp only [x, cursor, headAst, remaining, comp, fst, snd, Nat.unpair_pair, pack, cons]
          exact (Nat.left_le_pair (ast a) (pack rest)).trans_lt
            ((Nat.right_le_pair 1 (Nat.pair (ast a) (pack rest))).trans_lt small)
        apply equality_flag
        simp only [pair]
        exact bound (p:=128) (first.trans_lt (by decide)) (second.trans_le (by decide))
      have flagSmall : B 512 (Scalar.value same x) := by
        simp only [same, comp, pair, equalFlag_value, B]
        split <;> decide
      have first : Hit floorK fst x ∧ B 128 (Scalar.value fst x) :=
        ⟨f full,by simp only [x, cursor, fst, Nat.unpair_pair, B]; omega⟩
      have now : Hit floorK pos x ∧ B 128 (Scalar.value pos x) :=
        ⟨chain (chain (s full) (s right)) (f slot),by simp only [x, cursor, pos, comp, fst, snd, Nat.unpair_pair, B]; omega⟩
      have incFit : Scalar.value pos x < floorK := grow now.2 (by decide)
      have after : Hit floorK (comp inc pos) x ∧ B 128 (Scalar.value (comp inc pos) x) :=
        ⟨chain now.1 (i incFit),by simp only [x, cursor, pos, comp, fst, snd, inc, Nat.unpair_pair, B]; omega⟩
      have remain : Hit floorK tailRows x ∧ B 128 (Scalar.value tailRows x) :=
        ⟨tail,by simp only [x, cursor, tailRows, remaining, comp, fst, snd, Nat.unpair_pair, pack,
            cons, B]; omega⟩
      have zero : Hit floorK (lit 0) x ∧ B 128 (Scalar.value (lit 0) x) :=
        ⟨constHit full (by decide),by simp [lit, B]⟩
      have nextSmall : Hit floorK (comp inc pos) x ∧ B 64 (Scalar.value (comp inc pos) x) :=
        ⟨after.1, by simp only [x, cursor, pos, comp, fst, snd, inc, Nat.unpair_pair, B]; omega⟩
      have oldSmall : Hit floorK pos x ∧ B 64 (Scalar.value pos x) :=
        ⟨now.1, by simp only [x, cursor, pos, comp, fst, snd, Nat.unpair_pair, B]; omega⟩
      have lo := nest first remain nextSmall (show Hit floorK (lit 0) x ∧ B 64 (Scalar.value (lit 0) x)
        from ⟨zero.1, by simp [lit, B]⟩)
      have hi := nest first ⟨guard,guardSize⟩ oldSmall nextSmall
      exact ordered_choice (grow input (by decide)) comparison flagSmall lo hi
  · exact fun _ => id

private theorem frontier (needle : TypedSK.Ty) (input : needle = V ∨ needle = C) (i : Nat) :
    ∃ a tail j flag,
      ((Scalar.value step)^[i]) (cursor (ast needle) Γ 0 0) =
        cursor (ast needle) (a::tail) j flag ∧
      pack (a::tail) < 2^84 ∧ j ≤ 1 ∧ flag ≤ 2 := by
  cases i with
  | zero => exact ⟨V,[C],0,0,rfl,by decide +kernel,by decide,by decide⟩
  | succ i =>
    rw [Function.iterate_succ_apply]
    rcases input with rfl | rfl
    · change ∃ a tail j flag,
        ((Scalar.value step)^[i]) (Scalar.value step (cursor (ast V) (V::[C]) 0 0)) = _ ∧ _ ∧ _ ∧ _
      rw [step_cons, ite_eq_left rfl, Function.iterate_fixed (step_hit _ _ _ _ (by decide))]
      exact ⟨V,[C],0,1,rfl,by decide +kernel,by decide,by decide⟩
    · change ∃ a tail j flag,
        ((Scalar.value step)^[i]) (Scalar.value step (cursor (ast C) (V::[C]) 0 0)) = _ ∧ _ ∧ _ ∧ _
      rw [step_cons, ite_eq_right (by decide : C ≠ V)]
      cases i with
      | zero => exact ⟨C,[],1,0,rfl,by decide +kernel,by decide,by decide⟩
      | succ i =>
        rw [Function.iterate_succ_apply, step_cons, ite_eq_left rfl,
          Function.iterate_fixed (step_hit _ _ _ _ (by decide))]
        exact ⟨C,[],1,2,rfl,by decide +kernel,by decide,by decide⟩

private theorem sized (needle : TypedSK.Ty) (input : needle = V ∨ needle = C) (i : Nat) :
    B 900 (((Scalar.value step)^[i]) (cursor (ast needle) Γ 0 0)) := by
  obtain ⟨a,tail,j,flag,eq,room,hj,hf⟩ := frontier needle input i
  have small : ast needle ≤ 37 := by rcases input with rfl | rfl <;> decide +kernel
  rw [eq]
  apply bound (p:=450) (by unfold B; omega)
  exact bound (p:=225) (by unfold B; omega)
    (grow (bound (p:=112) (by unfold B; omega : B 112 j) (by unfold B; omega : B 112 flag)) (by decide))

private theorem count_hit (needle : TypedSK.Ty) (input : needle = V ∨ needle = C) :
    Hit cap (repeatStep step) (Nat.pair (cursor (ast needle) Γ 0 0) 75) := by
  have small : ast needle ≤ 37 := by rcases input with rfl | rfl <;> decide +kernel
  have seed : B 900 (cursor (ast needle) Γ 0 0) := sized needle input 0
  apply loop_at _ 75 cap floorK _ seed le_rfl le_rfl (by decide +kernel)
  · intro i _
    obtain ⟨a,tail,j,flag,eq,room,hj,hf⟩ := frontier needle input i
    rw [eq]
    exact visit _ _ _ _ _ small room hj hf
  · exact fun i _ => sized needle input i

private theorem finish_match (y : Nat) (fit : y < cap) : Hit cap matchPos y := by
  have right := (Nat.unpair_right_le y).trans_lt fit
  have inner := (Nat.unpair_right_le y.unpair.2).trans_lt right
  exact chain (chain (s fit) (s right)) (s inner)

theorem rank_at (needle : TypedSK.Ty) (input : needle = V ∨ needle = C) :
    Hit cap scalar (Nat.pair (ast needle) fields) := by
  let x := Nat.pair (ast needle) fields
  have full : x < cap := by rcases input with rfl | rfl <;> decide +kernel
  have right := (Nat.unpair_right_le x).trans_lt full
  have init := both (f full) (both (chain (s full) (f right))
    (both (constHit (n:=0) full (by decide +kernel)) (constHit (n:=0) full (by decide +kernel))))
  apply chain
  · apply chain (both init (chain (s full) (s right)))
    simp only [x, fields, pair, comp, fst, snd, lit, Nat.unpair_pair]
    exact count_hit needle input
  · simp only [fields, comp, repeatStep, pair, fst, snd, lit, Nat.unpair_pair]
    exact finish_match _ (grow (sized needle input 75) (by decide : 900 ≤ 4096))

theorem fixed_ranks :
    P4FormulaOrdinal.code.evaln cap (Nat.pair (ast V) fields) = some 1 ∧
    P4FormulaOrdinal.code.evaln cap (Nat.pair (ast C) fields) = some 2 := by
  have b := rank_at V (Or.inl rfl)
  have c := rank_at C (Or.inr rfl)
  simp only [Hit, fields, P4FormulaOrdinal.rank_value Γ _ 75 (by decide)] at b c
  exact ⟨b,c⟩

#print axioms fixed_ranks
end Roadmap45.ReportRoute
