import IdentityFrameBuild
import ProofTermAST
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.Postfix

open D5.S0.Rewriting
open TypedSK (Ty Term)
open TypedSKCodec (Bits Token putTokens termTokens tyTokens)
open TypedSKValueCodec (bitCode)
open TypeFieldAST (ast)
open P4ProofTermAST (term)
open Nat.Partrec (Code)
open private Scalar Scalar.value Scalar.code Scalar.correct lit arg pair fst snd comp
  repeatStep add add_value dispatch dispatch_value sub sub_value inc
  from D5.S0.Rewriting.TypedSKRunCode
open private cat cat_exact varFrame from ProofTermFrames
open private atomBits atom_exact from IdentityFrameBuild
open private packets_append from TypeFieldAST

/-- Each job is a tagged number. Empty work is precisely zero. -/
private def marker (t : Token) := Nat.pair 1 (bitCode (putTokens [t]))
private def ty (a : Ty) := Nat.pair 2 (ast a)
private def tree (t : Term) := Nat.pair 3 (term t)
private def state (todo : Nat) (out : Bits) := Nat.pair todo (bitCode out)

private def first (s : Scalar) := comp fst s
private def second (s : Scalar) := comp snd s
private def stack := fst
private def task := first stack
private def tail := second stack
private def kind := first task
private def data := second task
private def tag := first data
private def fields := second data
private def push (tag data tail : Scalar) := pair (pair tag data) tail
private def addToken (value : Scalar) := pair tail (comp cat (pair snd value))
private def pushType (child rest : Scalar) := push (lit 2) child rest
private def pushTerm (child rest : Scalar) := push (lit 3) child rest
private def token (t : Token) := push (lit 1) (lit (bitCode (putTokens [t]))) tail

private def expandType : Scalar :=
  pair (pushType (first fields) (pushType (second fields) (token .arrow))) snd

private def expandK : Scalar :=
  pair (pushType (first fields) (pushType (second fields) (token .k))) snd

private def expandS : Scalar :=
  pair (pushType (first (first fields))
    (pushType (second (first fields)) (pushType (second fields) (token .s)))) snd

private def expandApp : Scalar :=
  pair (pushTerm (first fields) (pushTerm (second fields) (token .app))) snd

private def visitType : Scalar :=
  dispatch tag (addToken (comp atomBits fields)) expandType

private def visitTerm : Scalar :=
  dispatch tag (addToken (comp varFrame fields))
    (dispatch (sub tag (lit 1)) expandK (dispatch (sub tag (lit 2)) expandS expandApp))

private def step : Scalar :=
  dispatch stack arg (dispatch (sub kind (lit 1)) (addToken data)
    (dispatch (sub kind (lit 2)) visitType visitTerm))

private theorem idle (out : Bits) : Scalar.value step (state 0 out) = state 0 out := by
  rw [step,dispatch_value]
  simp only [stack, state, fst, Nat.unpair_pair, ite_true, arg, id_eq]

private theorem runMarker (token : Token) (w : Nat) (out : Bits) :
    Scalar.value step (state (Nat.pair (marker token) w) out) =
      state w (out ++ putTokens [token]) := by
  have nonempty : Nat.pair (Nat.pair 1 (bitCode (putTokens [token]))) w ≠ 0 :=
    Nat.ne_of_gt ((show 0 < 1 by decide).trans_le ((Nat.left_le_pair _ _).trans (Nat.left_le_pair _ _)))
  simp only [step,dispatch_value,stack,state,fst,Nat.unpair_pair,nonempty,ite_false,
    sub_value,kind,task,first,comp,marker,lit,Nat.sub_self,ite_true,addToken,tail,second,
    pair,snd,data,cat_exact]

private theorem runAtom (n w : Nat) (out : Bits) :
    Scalar.value step (state (Nat.pair (ty (.atom n)) w) out) =
      state w (out ++ putTokens (tyTokens (.atom n))) := by
  have nonempty : Nat.pair (Nat.pair 2 (Nat.pair 0 n)) w ≠ 0 :=
    Nat.ne_of_gt ((show 0 < 2 by decide).trans_le ((Nat.left_le_pair _ _).trans (Nat.left_le_pair _ _)))
  simp only [step,dispatch_value,stack,state,fst,Nat.unpair_pair,nonempty,ite_false,
    sub_value,kind,task,first,comp,ty,lit,show 2 - 1 ≠ 0 by decide,Nat.sub_self,ite_true,
    visitType,tag,data,second,ast,addToken,tail,pair,snd,fields,atom_exact,cat_exact]

private theorem runVar (n w : Nat) (out : Bits) :
    Scalar.value step (state (Nat.pair (tree (.var n)) w) out) =
      state w (out ++ putTokens (termTokens (.var n))) := by
  have nonempty : Nat.pair (Nat.pair 3 (Nat.pair 0 n)) w ≠ 0 :=
    Nat.ne_of_gt ((show 0 < 3 by decide).trans_le ((Nat.left_le_pair _ _).trans (Nat.left_le_pair _ _)))
  have var : Scalar.value varFrame n = bitCode (putTokens (termTokens (.var n))) := by
    simpa only [P4ProofTermFrames.variableFrame, Scalar.correct, Part.some_inj] using
      P4ProofTermFrames.var_frame n
  simp only [step,dispatch_value,stack,state,fst,Nat.unpair_pair,nonempty,ite_false,
    sub_value,kind,task,first,comp,tree,lit,show 3 - 1 ≠ 0 by decide,show 3 - 2 ≠ 0 by decide,
    visitTerm,tag,data,second,term,ite_true,addToken,tail,pair,snd,fields,var,cat_exact]

private theorem runArrow (a b : Ty) (w : Nat) (out : Bits) :
    Scalar.value step (state (Nat.pair (ty (.arr a b)) w) out) =
      state (Nat.pair (ty a) (Nat.pair (ty b) (Nat.pair (marker .arrow) w))) out := by
  have nonempty : Nat.pair (Nat.pair 2 (ast (.arr a b))) w ≠ 0 :=
    Nat.ne_of_gt ((show 0 < 2 by decide).trans_le ((Nat.left_le_pair _ _).trans (Nat.left_le_pair _ _)))
  simp only [ast] at nonempty
  simp only [step,dispatch_value,stack,state,fst,Nat.unpair_pair,nonempty,ite_false,
    sub_value,kind,task,first,comp,ty,lit,show 2 - 1 ≠ 0 by decide,Nat.sub_self,ite_true,
    visitType,tag,data,second,ast,expandType,pushType,push,token,marker,tail,pair,snd,fields]

private theorem runK (a b : Ty) (w : Nat) (out : Bits) :
    Scalar.value step (state (Nat.pair (tree (.k a b)) w) out) =
      state (Nat.pair (ty a) (Nat.pair (ty b) (Nat.pair (marker .k) w))) out := by
  have nonempty : Nat.pair (Nat.pair 3 (term (.k a b))) w ≠ 0 :=
    Nat.ne_of_gt ((show 0 < 3 by decide).trans_le ((Nat.left_le_pair _ _).trans (Nat.left_le_pair _ _)))
  simp only [term] at nonempty
  simp only [step,dispatch_value,stack,state,fst,Nat.unpair_pair,nonempty,ite_false,
    sub_value,kind,task,first,comp,tree,lit,show 3 - 1 ≠ 0 by decide,show 3 - 2 ≠ 0 by decide,
    visitTerm,tag,data,second,term,expandK,pushType,push,token,marker,tail,pair,snd,fields,ty]
  rfl

private theorem runS (a b c : Ty) (w : Nat) (out : Bits) :
    Scalar.value step (state (Nat.pair (tree (.s a b c)) w) out) =
      state (Nat.pair (ty a) (Nat.pair (ty b) (Nat.pair (ty c) (Nat.pair (marker .s) w)))) out := by
  have nonempty : Nat.pair (Nat.pair 3 (term (.s a b c))) w ≠ 0 :=
    Nat.ne_of_gt ((show 0 < 3 by decide).trans_le ((Nat.left_le_pair _ _).trans (Nat.left_le_pair _ _)))
  simp only [term] at nonempty
  simp only [step,dispatch_value,stack,state,fst,Nat.unpair_pair,nonempty,ite_false,
    sub_value,kind,task,first,comp,tree,lit,show 3 - 1 ≠ 0 by decide,show 3 - 2 ≠ 0 by decide,
    visitTerm,tag,data,second,term,expandS,pushType,push,token,marker,tail,pair,snd,fields,ty]
  rfl

private theorem runApp (f x : Term) (w : Nat) (out : Bits) :
    Scalar.value step (state (Nat.pair (tree (.app f x)) w) out) =
      state (Nat.pair (tree f) (Nat.pair (tree x) (Nat.pair (marker .app) w))) out := by
  have nonempty : Nat.pair (Nat.pair 3 (term (.app f x))) w ≠ 0 :=
    Nat.ne_of_gt ((show 0 < 3 by decide).trans_le ((Nat.left_le_pair _ _).trans (Nat.left_le_pair _ _)))
  simp only [term] at nonempty
  simp only [step,dispatch_value,stack,state,fst,Nat.unpair_pair,nonempty,ite_false,
    sub_value,kind,task,first,comp,tree,lit,show 3 - 1 ≠ 0 by decide,show 3 - 2 ≠ 0 by decide,
    visitTerm,tag,data,second,term,expandApp,pushTerm,push,token,marker,tail,pair,snd,fields]
  rfl

private def typeSteps : Ty → Nat
  | .atom _ => 1
  | .arr a b => 1 + typeSteps a + typeSteps b + 1

private def steps : Term → Nat
  | .var _ => 1
  | .k a b => 1 + typeSteps a + typeSteps b + 1
  | .s a b c => 1 + typeSteps a + typeSteps b + typeSteps c + 1
  | .app f x => 1 + steps f + steps x + 1

private theorem typeLimit (a : Ty) : typeSteps a ≤ 3 * ast a + 1 := by
  induction a with
  | atom n => simp [typeSteps]
  | arr a b ha hb =>
    have children := Nat.add_le_pair (ast a) (ast b)
    have parent := Nat.add_le_pair 1 (Nat.pair (ast a) (ast b))
    rw [typeSteps,ast]
    omega

private theorem termLimit (t : Term) : steps t ≤ 3 * term t + 1 := by
  induction t with
  | var i => simp [steps]
  | k a b =>
    have ha := typeLimit a
    have hb := typeLimit b
    have children := Nat.add_le_pair (ast a) (ast b)
    have parent := Nat.add_le_pair 1 (Nat.pair (ast a) (ast b))
    rw [steps,term]
    omega
  | s a b c =>
    have ha := typeLimit a
    have hb := typeLimit b
    have hc := typeLimit c
    have children := Nat.add_le_pair (ast a) (ast b)
    have middle := Nat.add_le_pair (Nat.pair (ast a) (ast b)) (ast c)
    have parent := Nat.add_le_pair 2 (Nat.pair (Nat.pair (ast a) (ast b)) (ast c))
    rw [steps,term]
    omega
  | app f x hf hx =>
    have children := Nat.add_le_pair (term f) (term x)
    have parent := Nat.add_le_pair 3 (Nat.pair (term f) (term x))
    rw [steps,term]
    omega

private def run (n u : Nat) := (Scalar.value step)^[n] u

private theorem join (i j u : Nat) : run (i+j) u = run j (run i u) := by
  rw [Nat.add_comm, run, Function.iterate_add_apply]
  rfl

private theorem one (u : Nat) : run 1 u = Scalar.value step u := by simp [run]

private theorem visitTy (a : Ty) (w : Nat) (out : Bits) :
    run (typeSteps a) (state (Nat.pair (ty a) w) out) =
      state w (out ++ putTokens (tyTokens a)) := by
  induction a generalizing w out with
  | atom n => rw [typeSteps, one, runAtom]
  | arr a b ha hb =>
    rw [typeSteps, join, join, join, one (state _ _), runArrow, ha, hb, one, runMarker]
    simp only [tyTokens, packets_append, List.append_assoc]

private theorem visitTree (t : Term) (w : Nat) (out : Bits) :
    run (steps t) (state (Nat.pair (tree t) w) out) =
      state w (out ++ putTokens (termTokens t)) := by
  induction t generalizing w out with
  | var i => rw [steps, one, runVar]
  | k a b =>
    rw [steps, join, join, join, one (state _ _), runK, visitTy, visitTy, one, runMarker]
    simp only [termTokens, packets_append, List.append_assoc]
  | s a b c =>
    rw [steps, join, join, join, join, one (state _ _), runS, visitTy, visitTy, visitTy, one, runMarker]
    simp only [termTokens, packets_append, List.append_assoc]
  | app f x hf hx =>
    rw [steps, join, join, join, one (state _ _), runApp, hf, hx, one, runMarker]
    simp only [termTokens, packets_append, List.append_assoc]

private def init : Scalar := pair (push (lit 3) arg (lit 0)) (lit (bitCode []))
private def clock : Scalar := comp inc (add (add arg arg) arg)
private def emit : Scalar := comp snd (comp (repeatStep step) (pair init clock))

def serializer : Code := Scalar.code emit

theorem frame_exact (t : Term) :
    serializer.eval (term t) = Part.some (bitCode (putTokens (termTokens t))) := by
  have start : Scalar.value init (term t) = state (Nat.pair (tree t) 0) [] := rfl
  have times : Scalar.value clock (term t) = 3 * term t + 1 := by
    simp [clock,comp,inc,add_value,arg,Nat.succ_mul]
  have stable (n : Nat) (out : Bits) : run n (state 0 out) = state 0 out :=
    Function.iterate_fixed (idle out) n
  have enough := termLimit t
  obtain ⟨extra, budget⟩ := Nat.exists_eq_add_of_le enough
  rw [serializer, Scalar.correct]
  simp only [emit, comp, snd, repeatStep, pair, Nat.unpair_pair]
  change Part.some (run (Scalar.value clock (term t)) (Scalar.value init (term t))).unpair.2 = _
  rw [start, times, budget, join, visitTree, stable, List.nil_append, state, Nat.unpair_pair]

#print axioms frame_exact
end Roadmap45.Postfix
