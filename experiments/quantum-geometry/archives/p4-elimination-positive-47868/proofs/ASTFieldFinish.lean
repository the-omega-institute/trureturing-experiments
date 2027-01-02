import ASTBitCapacity

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ASTTableCapacity

open Nat.Partrec (Code)
open D5.S0.Rewriting D5.S0.Rewriting.P4Radix P4Radix.LoadCheck
open Roadmap45.IndexedWindow.Bounded (big)
open TypedSK (Ty)
open TypeFieldAST (ast success)
open P4Radix.Checker.Wide (evaln_comp_frame)
local notation "ceiling" => GuardBounds.cap
open private Scalar Scalar.code Scalar.value fst snd lit pred comp pair dispatch
  dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private active wire finish finishControl remainingWidth remainingValue payload headCode tailCode
  wrap from TypeFieldAST
open private D5.S0.Rewriting.TypeFieldAST.control from TypeFieldAST
open private finishDigit from OrderedASTTable
open private dispatchGate from ASTBitCapacity

private theorem gateValue {x f n : Nat} {g left right : Scalar} (input : B 1024 x)
    (test : Hit ceiling g x) (gf : Scalar.value g x = f) (small : B 512 f)
    (hit : (Scalar.code (if f = 0 then left else right)).evaln ceiling x = some n)
    (val : Scalar.value (if f = 0 then left else right) x = n) (out : B 512 n) :
    ((Scalar.code (dispatch g left right)).evaln ceiling x = some n) ∧
      Scalar.value (dispatch g left right) x = n := by
  have eq : Scalar.value (dispatch g left right) x = n := by
    rw [dispatch_value, gf]
    by_cases h : f = 0 <;> simpa only [h, ite_true, ite_false] using val
  have yes : Hit ceiling (if f = 0 then left else right) x := hit.trans (congrArg some val.symm)
  have flag : B 512 (Scalar.value g x) := gf.symm ▸ small
  have run := dispatchGate input test flag (eq.symm ▸ out)
    (fun h => by rw [gf] at h; simpa only [ite_eq_left h] using yes)
    (fun h => by rw [gf] at h; simpa only [ite_eq_right h] using yes)
  exact ⟨run.trans (congrArg some eq), eq⟩

private theorem atZero {x n : Nat} {g l r : Scalar} (fit : B 1024 x) (test : Hit ceiling g x)
    (flag : Scalar.value g x = 0) (body : (Scalar.code l).evaln ceiling x = some n ∧ Scalar.value l x = n)
    (out : B 512 n) : (Scalar.code (dispatch g l r)).evaln ceiling x = some n ∧
      Scalar.value (dispatch g l r) x = n :=
  gateValue (left:=l) (right:=r) fit test flag (b0 _)
    (by simpa only [ite_true] using body.1) (by simpa only [ite_true] using body.2) out

private theorem atOne {x n : Nat} {g l r : Scalar} (fit : B 1024 x) (test : Hit ceiling g x)
    (flag : Scalar.value g x = 1) (body : (Scalar.code r).evaln ceiling x = some n ∧ Scalar.value r x = n)
    (out : B 512 n) : (Scalar.code (dispatch g l r)).evaln ceiling x = some n ∧
      Scalar.value (dispatch g l r) x = n :=
  gateValue (left:=l) (right:=r) fit test flag (b1 _ (by decide))
    (by simpa only [one_ne_zero, ite_false] using body.1)
    (by simpa only [one_ne_zero, ite_false] using body.2) out

private def acceptedInput (t : Ty) : Nat :=
  Nat.pair 1 (Nat.pair 0 (Nat.pair (Nat.pair 1 0) (Nat.pair 1 (Nat.pair (ast t) 0))))

private theorem finalStackProjections {x : Nat} {v : Scalar} (h : Hit ceiling v x)
    (full : Scalar.value v x < ceiling) :
    Hit ceiling (headCode v) x ∧ Hit ceiling (comp fst (tailCode v)) x ∧ Hit ceiling (comp fst v) x := by
  have part := right h full
  have f2 := subR full
  have tail := right part f2
  have f3 := subR f2
  exact ⟨left part f2, left tail f3, left h full⟩

private theorem finishPaths {x : Nat} (full : x < ceiling) :
    Hit ceiling (headCode (comp snd D5.S0.Rewriting.TypeFieldAST.control)) x ∧
    Hit ceiling (comp fst (tailCode (comp snd D5.S0.Rewriting.TypeFieldAST.control))) x ∧
    Hit ceiling (comp fst (comp snd D5.S0.Rewriting.TypeFieldAST.control)) x ∧
    Hit ceiling (comp fst (comp fst D5.S0.Rewriting.TypeFieldAST.control)) x := by
  have con : Hit ceiling D5.S0.Rewriting.TypeFieldAST.control x := right (s full) (subR full)
  have cf := subR (subR full)
  let stack := comp snd D5.S0.Rewriting.TypeFieldAST.control
  have st : Hit ceiling stack x := right con cf
  have sf := subR cf
  have trio := finalStackProjections (v:=stack) st sf
  have m : Hit ceiling (comp fst (comp fst D5.S0.Rewriting.TypeFieldAST.control)) x :=
    left (left con cf) (subL cf)
  exact ⟨trio.1,trio.2.1,trio.2.2,m⟩

theorem finishAccepted (t : Ty) (input : B 1024 (acceptedInput t)) (out : B 512 (success t)) :
    (Scalar.code finish).evaln ceiling (acceptedInput t) = some (success t) ∧
      Scalar.value finish (acceptedInput t) = success t := by
  let x := acceptedInput t
  let tag := comp fst (comp fst D5.S0.Rewriting.TypeFieldAST.control)
  let st := comp snd D5.S0.Rewriting.TypeFieldAST.control
  let tail := tailCode st
  let head := headCode st
  have full := big enoughCap input
  obtain ⟨headHit, tailTest, stTest, tagTest⟩ := finishPaths (x:=x) full
  have tagVal : Scalar.value tag x = 1 := by
    simp only [tag, D5.S0.Rewriting.TypeFieldAST.control, comp, fst, snd, x, acceptedInput, Nat.unpair_pair]
  have prev : Hit ceiling (comp pred tag) x :=
    chain tagTest (smallPred (by rw [tagVal]; unfold B; decide))
  have prevVal : Scalar.value (comp pred tag) x = 0 := by simp only [comp, pred, tagVal]
  have stVal : Scalar.value (comp fst st) x = 1 := by
    simp only [st, D5.S0.Rewriting.TypeFieldAST.control, comp, fst, snd, x, acceptedInput, Nat.unpair_pair]
  have tailVal : Scalar.value (comp fst tail) x = 0 := by
    simp only [tail, tailCode, st, D5.S0.Rewriting.TypeFieldAST.control, comp, fst, snd, x, acceptedInput, Nat.unpair_pair]
    rfl
  have wrapped : Hit ceiling (wrap 1 head) x := both (constHit full (by decide +kernel)) headHit
  have exactValue : Scalar.value (wrap 1 head) x = success t := by
    simp only [wrap, head, headCode, st, D5.S0.Rewriting.TypeFieldAST.control, comp, pair, lit, fst, snd,
      x, acceptedInput, success, Nat.unpair_pair]
  have leaf := atZero (r:=lit 0) input tailTest tailVal ⟨wrapped.trans (congrArg some exactValue), exactValue⟩ out
  have other := atOne (l:=lit 0) input stTest stVal leaf out
  have middle := atOne (l:=lit 0) input tagTest tagVal other out
  have controlDone := atZero (r:=lit 0) input prev prevVal middle out
  have load : Hit ceiling payload x := left (s full) (subR full)
  have widthTest : Hit ceiling remainingWidth x := left load (subL (subR full))
  have valueTest : Hit ceiling remainingValue x := right load (subL (subR full))
  have w0 : Scalar.value remainingWidth x = 0 := by
    simp only [remainingWidth, payload, comp, fst, snd, x, acceptedInput, Nat.unpair_pair]
    rfl
  have d0 : Scalar.value remainingValue x = 0 := by
    simp only [remainingValue, payload, comp, fst, snd, x, acceptedInput, Nat.unpair_pair]
    rfl
  have validValue := atZero (r:=lit 0) input valueTest d0 controlDone out
  have validWidth := atZero (r:=lit 0) input widthTest w0 validValue out
  have f1 : Scalar.value fst x = 1 := by simp only [fst, x, acceptedInput, Nat.unpair_pair]
  exact atOne (l:=lit 0) input (f full) f1 validWidth out

#print axioms finishAccepted
end Roadmap45.ASTTableCapacity
