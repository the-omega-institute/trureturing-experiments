import HeadLeaves

set_option autoImplicit false
namespace D5.S0.Rewriting.P4AbstractionWalk

open TypedSK (Ty Term)
open Nat.Partrec (Code)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open P4ProofTermAST (term)
open P4Walk (termFuel request)
open private wire whenPresent afterInference stage comp_value from CheckedCompact
open private leaf from HeadLeaves
open private body from HeadMerge
open private compactAbstract abstractHead from D5.S0.Rewriting.TypedSKProofEvidence
open private queue visit machine push todo values job payload tag fields
  save next put top rest ft sd descend readValues initial run_term work_nonzero queue_nonzero
  from Walk
open private Scalar Scalar.value Scalar.code Scalar.correct arg lit fst snd comp pair
  choose repeatStep dispatch dispatch_value sub sub_value
  from D5.S0.Rewriting.TypedSKRunCode

private def env (Γ : List Ty) (a : Ty) (fuel : Nat) : Nat :=
  Nat.pair (Nat.pair (pack Γ) (ast a)) fuel

private def localCtx : Scalar := ft fst
private def ΓCode : Scalar := ft localCtx
private def typeCode : Scalar := sd localCtx
private def quota : Scalar := sd fst
private def compact : Scalar := comp (comp (whenPresent afterInference) stage)
  (pair (pair ΓCode (pair typeCode payload)) quota)
private def leafCode : Scalar := comp leaf (pair localCtx payload)
private def mergeCode : Scalar :=
  comp body (pair typeCode (pair (top (rest values)) (top values)))

private def assemble : Scalar := next (sd todo) (save mergeCode (rest (rest values)))
private def fallback : Scalar := choose (sub (lit 3) tag) descend (put leafCode)
private def task : Scalar := choose compact fallback (put compact)
private def step : Scalar := choose todo arg (choose (ft job) assemble task)

private theorem choice_value (c l r : Scalar) (n : Nat) :
    Scalar.value (choose c l r) n =
      if Scalar.value c n = 0 then Scalar.value l n else Scalar.value r n := rfl

private theorem pair_value (l r : Scalar) (n : Nat) :
    Scalar.value (pair l r) n = Nat.pair (Scalar.value l n) (Scalar.value r n) := rfl

private theorem compact_value (Γ : List Ty) (a : Ty) (n : Nat) (t : Term) (w v : Nat)
    (enough : termFuel t ≤ n) :
    Scalar.value compact (machine (env Γ a n) (queue (visit t) w) v) =
      wire (compactAbstract Γ a t) := by
  have law := P4CheckedCompact.exact_compact_checked Γ a t n enough
  rw [P4CheckedCompact.code, Scalar.correct, Part.some_inj] at law
  rw [compact, comp_value]
  have operand : Scalar.value (pair (pair ΓCode (pair typeCode payload)) quota)
      (machine (env Γ a n) (queue (visit t) w) v) = P4CheckedCompact.input Γ a t n := by
    simp only [pair_value, ΓCode, typeCode, quota, localCtx, machine, env, todo, job, payload,
      comp, ft, sd, fst, snd, visit, queue, arg, id_eq, P4CheckedCompact.input, Nat.unpair_pair]
  rw [operand]
  exact law

private theorem nonzero_wire (b : Ty) (u : Term) : wire (some (b,u)) ≠ 0 :=
  Nat.ne_of_gt (Nat.left_le_pair _ _)

private theorem on_visit (ctx w v : Nat) (t : Term) :
    Scalar.value step (machine ctx (queue (visit t) w) v) =
      Scalar.value task (machine ctx (queue (visit t) w) v) := by
  simp only [step, choice_value, todo, job, machine, ft, sd, comp, fst, snd, queue, visit,
    Nat.unpair_pair, work_nonzero, arg, id_eq, Nat.one_ne_zero, ite_false]

private theorem compact_intro (Γ : List Ty) (a : Ty) (n : Nat) (t : Term) (w v : Nat)
    (b : Ty) (u : Term) (enough : termFuel t ≤ n) (found : compactAbstract Γ a t = some (b,u)) :
    Scalar.value step (machine (env Γ a n) (queue (visit t) w) v) =
      machine (env Γ a n) w (push (wire (some (b,u))) v) := by
  have value := compact_value Γ a n t w v enough
  rw [found] at value
  rw [on_visit]
  simp only [task, choice_value, value, nonzero_wire, ite_false]
  simp only [machine, queue] at value
  simp only [put, next, save, pair_value, comp_value, values, todo, ft, sd, fst, snd,
    machine, queue, push, arg, id_eq, Nat.unpair_pair, value, lit]

private theorem fallback_app (Γ : List Ty) (a : Ty) (n : Nat) (f x : Term) (w v : Nat)
    (enough : termFuel (.app f x) ≤ n) (miss : compactAbstract Γ a (.app f x) = none) :
    Scalar.value step (machine (env Γ a n) (queue (visit (.app f x)) w) v) =
      machine (env Γ a n) (queue (visit f) (queue (visit x) (queue 1 w))) v := by
  have value := compact_value Γ a n (.app f x) w v enough
  rw [miss, wire] at value
  rw [on_visit]
  simp only [task, choice_value, value, ite_true]
  simp only [fallback, choice_value, tag, fields, payload, term, lit, sub_value, Nat.sub_self,
    descend, next, pair_value, values, comp_value, ft, sd, fst, snd, job, todo, machine,
    queue, visit, arg, id_eq, Nat.unpair_pair, ite_true]

private theorem assemble_value (Γ : List Ty) (a : Ty) (n : Nat) (f x : Term) (w v : Nat)
    (miss : compactAbstract Γ a (.app f x) = none) :
    Scalar.value step (machine (env Γ a n) (queue 1 w)
      (push (wire (abstractHead Γ a x)) (push (wire (abstractHead Γ a f)) v))) =
      machine (env Γ a n) w (push (wire (abstractHead Γ a (.app f x))) v) := by
  have eq := P4AbstractMerge.original_application Γ a f x miss
  rw [P4AbstractMerge.code, Scalar.correct, Part.some_inj] at eq
  have value : Scalar.value mergeCode (machine (env Γ a n) (queue 1 w)
      (push (wire (abstractHead Γ a x)) (push (wire (abstractHead Γ a f)) v))) =
        wire (abstractHead Γ a (.app f x)) := by
    rw [mergeCode, comp_value]
    have operand : Scalar.value (pair typeCode (pair (top (rest values)) (top values)))
        (machine (env Γ a n) (queue 1 w)
          (push (wire (abstractHead Γ a x)) (push (wire (abstractHead Γ a f)) v))) =
        P4AbstractMerge.input a (abstractHead Γ a f) (abstractHead Γ a x) := by
      simp only [pair_value, comp_value, typeCode, localCtx, env, top, rest, values, machine, push,
        P4AbstractMerge.input, ft, sd, fst, snd, Nat.unpair_pair, arg, id_eq]
    rw [operand]
    exact eq
  have one : (1 : Nat).unpair.1 = 0 := by decide
  have pending : Scalar.value todo (machine (env Γ a n) (queue 1 w)
      (push (wire (abstractHead Γ a x)) (push (wire (abstractHead Γ a f)) v))) ≠ 0 := by
    simp only [todo, comp_value, machine, arg, id_eq, ft, sd, fst, snd, Nat.unpair_pair]
    exact queue_nonzero 1 w (by decide)
  have isMerge : Scalar.value (ft job) (machine (env Γ a n) (queue 1 w)
      (push (wire (abstractHead Γ a x)) (push (wire (abstractHead Γ a f)) v))) = 0 := by
    simp only [ft, comp_value, job, todo, machine, queue, arg, id_eq, sd, fst, snd,
      Nat.unpair_pair, one]
  simp only [step, choice_value, pending, isMerge, ite_false, ite_true]
  simp only [machine, queue, push] at value
  simp only [assemble, next, save, comp_value, pair_value, value, rest, values, todo, machine,
    queue, arg, id_eq, ft, sd, fst, snd, push, lit, Nat.unpair_pair]

#print axioms compact_intro
#print axioms fallback_app
#print axioms assemble_value

private theorem fallback_leaf (Γ : List Ty) (a : Ty) (n : Nat) (t : Term) (w v : Nat)
    (enough : termFuel t ≤ n) (miss : compactAbstract Γ a t = none)
    (noChildren : 3 - (term t).unpair.1 ≠ 0)
    (holds : Scalar.value leaf (Nat.pair (Nat.pair (pack Γ) (ast a)) (term t)) =
      wire (abstractHead Γ a t)) :
    Scalar.value step (machine (env Γ a n) (queue (visit t) w) v) =
      machine (env Γ a n) w (push (wire (abstractHead Γ a t)) v) := by
  have value := compact_value Γ a n t w v enough
  rw [miss, wire] at value
  have tagValue : Scalar.value (sub (lit 3) tag) (machine (env Γ a n) (queue (visit t) w) v) =
      3 - (term t).unpair.1 := by
    simp only [sub_value, lit, tag, payload, job, todo, ft, sd, comp_value, fst, snd, machine,
      queue, visit, arg, id_eq, Nat.unpair_pair]
  have leafValue :
      Scalar.value leafCode (machine (env Γ a n) (queue (visit t) w) v) =
        wire (abstractHead Γ a t) := by
    rw [leafCode, comp_value]
    have key : Scalar.value (pair localCtx payload) (machine (env Γ a n) (queue (visit t) w) v) =
        Nat.pair (Nat.pair (pack Γ) (ast a)) (term t) := by
      simp only [pair_value, comp_value, localCtx, payload, job, todo, ft, sd, machine, env,
        queue, visit, fst, snd, arg, id_eq, Nat.unpair_pair]
    rw [key]
    exact holds
  rw [on_visit]
  simp only [task, choice_value, value, ite_true]
  simp only [fallback, choice_value, tagValue, noChildren, ite_false]
  simp only [machine, queue] at leafValue
  simp only [put, next, save, comp_value, pair_value, values, todo, ft, sd, fst, snd, machine,
    queue, push, arg, id_eq, leafValue, Nat.unpair_pair, lit]

private def steps (Γ : List Ty) (a : Ty) (t : Term) : Nat :=
  match compactAbstract Γ a t with
  | some _ => 1
  | none => match t with
    | .app f x => 1 + steps Γ a f + steps Γ a x + 1
    | .var _ | .k _ _ | .s _ _ _ => 1
termination_by structural t

private def run (n v : Nat) : Nat := (Scalar.value step)^[n] v

private theorem run_add (m n v : Nat) : run (m+n) v = run n (run m v) := by
  rw [Nat.add_comm, run, Function.iterate_add_apply]
  rfl

private theorem run_one (v : Nat) : run 1 v = Scalar.value step v := by simp [run]

private theorem path (Γ : List Ty) (a : Ty) (n : Nat) (t : Term) (w v : Nat)
    (enough : termFuel t ≤ n) :
    run (steps Γ a t) (machine (env Γ a n) (queue (visit t) w) v) =
      machine (env Γ a n) w (push (wire (abstractHead Γ a t)) v) := by
  induction t generalizing w v with
  | var i =>
    cases i with
    | zero =>
      cases result : compactAbstract Γ a (.var 0) with
      | some p =>
        obtain ⟨b,u⟩ := p
        rw [steps, result, run_one, compact_intro Γ a n (.var 0) w v b u enough result]
        simp [abstractHead, result]
      | none =>
        rw [steps, result, run_one]
        exact fallback_leaf Γ a n (.var 0) w v enough result (by decide)
          (P4AbstractLeaves.var_zero Γ a result)
    | succ i =>
      cases result : compactAbstract Γ a (.var (i+1)) with
      | some p =>
        obtain ⟨b,u⟩ := p
        rw [steps, result, run_one, compact_intro Γ a n (.var (i+1)) w v b u enough result]
        simp [abstractHead, result]
      | none =>
        rw [steps, result, run_one]
        exact fallback_leaf Γ a n (.var (i+1)) w v enough result
          (by simp [term]) (P4AbstractLeaves.var_succ Γ a i result)
  | k b c =>
    cases result : compactAbstract Γ a (.k b c) with
    | some p =>
      obtain ⟨d,u⟩ := p
      rw [steps, result, run_one, compact_intro Γ a n (.k b c) w v d u enough result]
      simp [abstractHead, result]
    | none =>
      rw [steps, result, run_one]
      exact fallback_leaf Γ a n (.k b c) w v enough result
        (by simp [term]) (P4AbstractLeaves.k_leaf Γ a b c result)
  | s b c d =>
    cases result : compactAbstract Γ a (.s b c d) with
    | some p =>
      obtain ⟨e,u⟩ := p
      rw [steps, result, run_one, compact_intro Γ a n (.s b c d) w v e u enough result]
      simp [abstractHead, result]
    | none =>
      rw [steps, result, run_one]
      exact fallback_leaf Γ a n (.s b c d) w v enough result
        (by simp [term]) (P4AbstractLeaves.s_leaf Γ a b c d result)
  | app f x hf hx =>
    cases result : compactAbstract Γ a (.app f x) with
    | some p =>
      obtain ⟨b,u⟩ := p
      rw [steps, result, run_one, compact_intro Γ a n (.app f x) w v b u enough result]
      simp [abstractHead, result]
    | none =>
      have size : 1 + termFuel f + termFuel x + 1 ≤ n := enough
      have roomF : termFuel f ≤ n := by omega
      have roomX : termFuel x ≤ n := by omega
      rw [steps, result, run_add, run_add, run_add, run_one, run_one,
        fallback_app Γ a n f x w v enough result, hf _ _ roomF, hx _ _ roomX,
        assemble_value Γ a n f x w v result]

#print axioms path

private theorem steps_le (Γ : List Ty) (a : Ty) (t : Term) :
    steps Γ a t ≤ termFuel t := by
  induction t with
  | var i => cases h : compactAbstract Γ a (.var i) <;> simp [steps, h, termFuel]
  | k b c => cases h : compactAbstract Γ a (.k b c) <;> simp [steps, h, termFuel]
  | s b c d => cases h : compactAbstract Γ a (.s b c d) <;> simp [steps, h, termFuel]
  | app f x hf hx =>
    cases h : compactAbstract Γ a (.app f x) <;> simp only [steps, h, termFuel] <;> omega

private theorem halted (ctx v n : Nat) :
    run n (machine ctx 0 v) = machine ctx 0 v := by
  have fixed : Scalar.value step (machine ctx 0 v) = machine ctx 0 v := by
    simp only [step, choice_value, todo, comp_value, ft, sd, arg, id_eq, machine, fst, snd,
      Nat.unpair_pair, ite_true]
  exact Function.iterate_fixed fixed n

/-- Abstraction with the same first-choice compact shortcut and fallback
as the P2 producer. The numeric program computes all intermediate terms. -/
def code : Code := Scalar.code (comp readValues (comp (repeatStep step) (pair initial snd)))

def input (Γ : List Ty) (a : Ty) (t : Term) (fuel : Nat) : Nat :=
  request (env Γ a fuel) t fuel

theorem exact_abstract (Γ : List Ty) (a : Ty) (t : Term) (fuel : Nat)
    (enough : termFuel t ≤ fuel) :
    code.eval (input Γ a t fuel) = Part.some (wire (abstractHead Γ a t)) := by
  have sent : Scalar.value initial (input Γ a t fuel) =
      machine (env Γ a fuel) (queue (visit t) 0) 0 := by
    simp [initial, input, request, pair_value, comp_value, ft, sd, fst, snd, lit, machine,
      queue, visit]
  have fuelValue : Scalar.value snd (input Γ a t fuel) = fuel := by simp [input, request, snd]
  have trajectory : run fuel (machine (env Γ a fuel) (queue (visit t) 0) 0) =
      machine (env Γ a fuel) 0 (push (wire (abstractHead Γ a t)) 0) := by
    obtain ⟨restFuel, parts⟩ := Nat.exists_eq_add_of_le ((steps_le Γ a t).trans enough)
    conv_lhs => arg 1; rw [parts]
    rw [run_add, path Γ a fuel t 0 0 enough, halted]
  rw [code, Scalar.correct]
  simp only [comp_value, pair_value, sent, fuelValue]
  have computed : Scalar.value (repeatStep step)
      (Nat.pair (machine (env Γ a fuel) (queue (visit t) 0) 0) fuel) =
        machine (env Γ a fuel) 0 (push (wire (abstractHead Γ a t)) 0) := by
    simpa only [repeatStep, run, Nat.unpair_pair] using trajectory
  rw [computed]
  simp [readValues, top, sd, ft, values, arg, fst, snd, comp_value, machine, push]

#print axioms exact_abstract
end D5.S0.Rewriting.P4AbstractionWalk
