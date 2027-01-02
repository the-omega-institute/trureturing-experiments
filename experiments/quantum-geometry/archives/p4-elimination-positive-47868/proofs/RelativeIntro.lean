import RelativeChoice

set_option autoImplicit false
set_option exponentiation.threshold 4096
set_option maxRecDepth 8192
namespace Roadmap45.RelativeRuleBudget

open Nat.Partrec (Code)
open D5.S0.Rewriting
open P4Radix.LoadCheck (B Hit f s chain both constHit)
open GuardBounds (cap)
open private Scalar Scalar.code Scalar.value fst snd comp pair lit arg choose
  from D5.S0.Rewriting.TypedSKRunCode
open private introCore introCore_code col from CompactRule
open private actualIntro introColumn resultColumn indexValue from FactoredRules
open private evaln_comp_at evaln_pair_at from GuardBounds
open private branch from Branch06

def columnArgs (j : Nat) := Nat.pair rowWire j

theorem intro_of_columns
    (left : P4CompactRowRead.read.evaln cap (columnArgs 0) = some 1)
    (right : P4CompactRowRead.read.evaln cap (columnArgs 1) = some 1)
    (predOne : P4PairPredecessor.code.evaln cap 1 = some 0) :
    P4CompactIntro.readThenIntro.evaln cap introArgs = some 0 := by
  have fit : introArgs < cap := by decide +kernel
  have read (j : Nat) (hj : j ≤ 1) :
      (Scalar.code (pair snd (lit j))).evaln cap introArgs = some (columnArgs j) := by
    exact eval_hit (both (s fit) (constHit (n:=j) fit (hj.trans_lt (by decide +kernel))))
      (by simp only [columnArgs, pair, snd, lit, introArgs, Nat.unpair_pair])
  have colExact (j : Nat) (hj : j ≤ 1)
      (atColumn : P4CompactRowRead.read.evaln cap (columnArgs j) = some 1) :
      (Scalar.code (col j)).evaln cap introArgs = some 0 :=
    evaln_comp_at _ _ _ _ _ (evaln_comp_at _ _ _ _ _ (read j hj) atColumn) predOne
  have leftV : Scalar.value (comp fst (comp fst snd)) introArgs = 3 := by decide +kernel
  have leftRead : Hit cap (comp fst (comp fst snd)) introArgs :=
    (Read.hit (Read.along Read.left (Read.along Read.left Read.right)) fit).1
  have worldRead := eval_hit (f fit) (show Scalar.value fst introArgs = 0 by decide +kernel)
  have packet := evaln_pair_at _ _ _ _ _ (evaln_pair_at _ _ _ _ _ (eval_hit leftRead leftV) worldRead)
    (evaln_pair_at _ _ _ _ _ (colExact 0 (by decide) left) (colExact 1 (by decide) right))
  let x := Nat.pair (Nat.pair 3 0) (Nat.pair 0 0)
  have room : B 1024 x := by unfold B x; decide
  have big : x < cap := IndexedWindow.Bounded.big cap_enough room
  have budget : 2^2049 ≤ cap := cap_enough
  have early : IndexedWindow.Bounded.enough (cap-1) := (by decide +kernel : 2^2049 ≤ cap-1)
  have low : x < cap-1 := IndexedWindow.Bounded.big early room
  have test : Hit cap introColumn x :=
    (Read.hit (Read.along Read.left Read.right) big).1
  have flag : Scalar.value introColumn x = 0 := by simp only [introColumn, x, comp, fst, snd, Nat.unpair_pair]
  have emit : Hit cap actualIntro x := by
    unfold actualIntro
    apply branch budget room test (by rw [flag]; unfold B; decide)
      (constHit big (by decide +kernel)) (constHit low (by decide +kernel))
    · intro impossible
      exact False.elim (impossible flag)
    · intro impossible
      exact False.elim (impossible flag)
  have finish : (Scalar.code actualIntro).evaln cap x = some 0 :=
    eval_hit emit (by simp only [actualIntro, choose, flag, ite_true, lit])
  have core : (Scalar.code introCore).evaln cap introArgs = some 0 :=
    evaln_comp_at _ _ _ _ _ packet finish
  rwa [introCore_code] at core

#print axioms intro_of_columns
end Roadmap45.RelativeRuleBudget
