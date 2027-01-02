import Walk
import PairBoundaryCode

set_option autoImplicit false
namespace D5.S0.Rewriting.P4InferencePrefer

open TypedSK (Ty Term infer)
open Nat.Partrec (Code)
open TypeFieldAST (ast)
open TypeFieldSequence (pack)
open P4ProofTermAST (term)
open P4Walk (termFuel request)
open private queue
  ft sd from Walk
open private pickScalar got from FormulaTableReads
open private equalFlag equalFlag_value from PairBoundaryCode
open private Scalar Scalar.value Scalar.code Scalar.correct arg lit fst snd comp pair
  choose repeatStep sub sub_value dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode

private def machine (ctx jobs vals : Nat) : Nat := Nat.pair vals (Nat.pair jobs ctx)
private def todo : Scalar := ft snd
private def values : Scalar := fst
private def environment : Scalar := sd snd
private def next (jobs vals : Scalar) : Scalar := pair vals (pair jobs environment)

private def push (v s : Nat) : Nat := Nat.pair v s
private def put (v : Scalar) : Scalar := next (sd todo) (pair v values)
private def readValues : Scalar := ft values

private def job : Scalar := ft todo
private def tag : Scalar := ft job
private def fields : Scalar := sd job
private def visit (t : Term) : Nat := term t
private def ready : Nat := Nat.pair 4 0
private def descendJobs : Scalar :=
  pair (ft fields) (pair (sd fields) (pair (pair (lit 4) (lit 0)) (sd todo)))
private def initial : Scalar := pair (lit 0) (pair (pair (sd fst) (lit 2)) (ft fst))

private def marked (s : Scalar) : Scalar := pair (lit 1) s
private def arrow (a b : Scalar) : Scalar := marked (pair a b)
private def toCompact : Scalar := choose fst (pair (lit 2) snd) arg
private def toAST : Scalar := choose (comp equalFlag (pair fst (lit 2))) arg (pair (lit 0) snd)
private def packType : Scalar := choose arg (lit 0) (comp toCompact snd)
private def unpackType : Scalar := choose arg (lit 0) (marked toAST)
private def small : Option Ty → Nat
  | none => 0
  | some (.atom n) => Nat.pair 2 n
  | some (.arr a b) => ast (.arr a b)
private def lookup : Scalar := comp packType (comp pickScalar (pair environment fields))
private def kType : Scalar := arrow (ft fields) (arrow (sd fields) (ft fields))
private def sType : Scalar :=
  let a := ft (ft fields)
  let b := sd (ft fields)
  let c := sd fields
  arrow (arrow a (arrow b c)) (arrow (arrow a b) (arrow a c))

private def assembleValues : Scalar :=
  let x := ft values
  let fs := sd values
  let f := ft fs
  let packedType := f
  let children := sd packedType
  let dom := ft children
  let cod := sd children
  let agree := comp equalFlag (pair dom (comp toAST x))
  let matched := choose agree (lit 0) (comp toCompact cod)
  let arrowApp := choose (comp equalFlag (pair (ft packedType) (lit 1))) (lit 0) matched
  let out := choose f (lit 0) (choose x (lit 0) arrowApp)
  pair out (sd fs)

private def isApp : Scalar := comp equalFlag (pair tag (lit 3))
private def leafType : Scalar := dispatch tag lookup
  (dispatch (comp equalFlag (pair tag (lit 1))) sType kType)

private def workOut : Scalar := dispatch (sd todo) todo (dispatch isApp (sd todo) descendJobs)
private def valueOut : Scalar := dispatch (sd todo) values
  (dispatch isApp (dispatch (sub tag (lit 3)) (pair leafType values) assembleValues) values)
private def step : Scalar := next workOut valueOut

private theorem visit_app (ctx w v : Nat) (waiting : w ≠ 0) (f x : Term) :
    Scalar.value step (machine ctx (queue (visit (.app f x)) w) v) =
      machine ctx (queue (visit f) (queue (visit x) (queue ready w))) v := by
  simp only [step, dispatch_value, workOut, valueOut, isApp, leafType, todo, values, job, tag, fields, descendJobs, next, environment, ft, sd,
    machine, waiting, ite_false, arg, id_eq, comp, pair, fst, snd, lit, equalFlag_value, sub_value, visit, term, ready,
    Nat.unpair_pair, queue]
  rfl

private theorem visit_k (ctx w v : Nat) (waiting : w ≠ 0) (a b : Ty) :
    Scalar.value step (machine ctx (queue (visit (.k a b)) w) v) =
      machine ctx w (push (small (infer [] (.k a b))) v) := by
  simp [step, dispatch_value, workOut, valueOut, isApp, leafType, todo, values, job, tag, fields, marked, arrow,
    kType, next, environment, ft, sd, machine, arg, comp, pair, fst, snd, lit, equalFlag_value,
    push, visit, term, got, ast, small, infer, queue, waiting, sub_value]

private theorem visit_s (ctx w v : Nat) (waiting : w ≠ 0) (a b c : Ty) :
    Scalar.value step (machine ctx (queue (visit (.s a b c)) w) v) =
      machine ctx w (push (small (infer [] (.s a b c))) v) := by
  simp [step, dispatch_value, workOut, valueOut, isApp, leafType, todo, values, job, tag, fields, marked, arrow,
    sType, next, environment, ft, sd, machine, arg, comp, pair, fst, snd, lit, equalFlag_value,
    push, visit, term, got, ast, small, infer, queue, waiting, sub_value]

private theorem pair_pos (a b : Nat) (h : 0 < a) : Nat.pair a b ≠ 0 :=
  Nat.ne_of_gt (h.trans_le (Nat.left_le_pair a b))

private theorem pair_one (a : Nat) : Nat.pair 1 a ≠ 0 := pair_pos 1 a (by decide)
private theorem pair_two (a : Nat) : Nat.pair 2 a ≠ 0 := pair_pos 2 a (by decide)

private theorem ast_compact (t : Ty) : Scalar.value toCompact (ast t) = small (some t) := by
  cases t <;> simp [toCompact, choose, comp, pair, arg, fst, snd, lit, ast, small]

private theorem compact_ast (t : Ty) : Scalar.value toAST (small (some t)) = ast t := by
  cases t <;> simp [toAST, choose, comp, pair, arg, fst, snd, lit, equalFlag_value, ast, small]

private theorem pack_correct (t : Option Ty) : Scalar.value packType (got t) = small t := by
  cases t with
  | none => rfl
  | some t => simpa [packType, choose, arg, comp, snd, lit, got, pair_one] using ast_compact t

private theorem unpack_correct (t : Option Ty) : Scalar.value unpackType (small t) = got t := by
  cases t with
  | none => rfl
  | some t =>
    cases t with
    | atom s =>
      have nz : Nat.pair 2 s ≠ 0 := pair_two s
      simp [unpackType, toAST, choose, arg, comp, fst, snd, pair, lit, small, got, ast, nz, marked, equalFlag_value]
    | arr a b =>
      have nz : Nat.pair 1 (Nat.pair (ast a) (ast b)) ≠ 0 := Nat.ne_of_gt (Nat.left_le_pair _ _)
      simp [unpackType, toAST, choose, arg, comp, fst, snd, pair, lit, small, got, ast, nz, marked, equalFlag_value]

private theorem visit_var (Γ : List Ty) (w v i : Nat) (waiting : w ≠ 0) :
    Scalar.value step (machine (pack Γ) (queue (visit (.var i)) w) v) =
      machine (pack Γ) w (push (small (infer Γ (.var i))) v) := by
  have h : Scalar.value pickScalar (Nat.pair (pack Γ) i) = got Γ[i]? := by
    apply Part.some_inj.mp
    exact (Scalar.correct pickScalar _).symm.trans (P4FormulaTableReads.pick_at Γ i)
  simp only [step, dispatch_value, workOut, valueOut, isApp, leafType, todo, values, job, tag, fields, lookup, next, environment,
    ft, sd, machine, arg, id_eq, comp, pair, fst, snd, lit, push, visit, term,
    Nat.unpair_pair, queue, waiting, equalFlag_value, sub_value, ite_false, ite_true, infer]
  exact congrArg (fun y => Nat.pair (Nat.pair y v) (Nat.pair w (pack Γ)))
    ((congrArg (Scalar.value packType) h).trans (pack_correct _))

private theorem marked_ne_zero (a : Nat) : Nat.pair 1 a ≠ 0 :=
  Nat.ne_of_gt (Nat.left_le_pair _ _)

private def applyTy (f x : Option Ty) : Option Ty :=
  match f, x with
  | some (.arr a b), some c => if a = c then some b else none
  | _, _ => none

private theorem visit_assemble (ctx w v : Nat) (waiting : w ≠ 0) (f x : Option Ty) :
    Scalar.value step (machine ctx (queue ready w) (push (small x) (push (small f) v))) =
      machine ctx w (push (small (applyTy f x)) v) := by
  cases f with
  | none =>
    cases x <;> simp [step, choose, dispatch_value, workOut, valueOut, isApp, leafType, equalFlag_value, tag, ready, sub_value, waiting, todo, values, job, assembleValues, next, environment,
      ft, sd, machine, arg, comp, pair, fst, snd, lit, push, queue, small, applyTy]
  | some fn =>
    cases fn with
    | atom n =>
      cases x <;> simp [step, choose, dispatch_value, workOut, valueOut, isApp, leafType, equalFlag_value, tag, ready, sub_value, waiting, todo, values, job, assembleValues, next, environment,
        ft, sd, machine, arg, comp, pair, fst, snd, lit, push, got, queue, marked_ne_zero, small, ast, equalFlag_value, toCompact, toAST, pair_one, pair_two, applyTy]
    | arr a b =>
      cases x with
      | none =>
        simp [step, choose, dispatch_value, workOut, valueOut, isApp, leafType, equalFlag_value, tag, ready, sub_value, waiting, todo, values, job, assembleValues, next, environment,
          ft, sd, machine, arg, comp, pair, fst, snd, lit, push, got, queue, marked_ne_zero, small, ast, equalFlag_value, toCompact, toAST, pair_one, pair_two, applyTy]
      | some c =>
        have ast_eq (a c : Ty) : ast a = ast c ↔ a = c := ⟨fun eq => TypeFieldAST.ast_injective eq, congrArg ast⟩
        have cnz : small (some c) ≠ 0 := by cases c <;> simp [small, ast, pair_one, pair_two]
        simp only [step, choose, dispatch_value, workOut, valueOut, isApp, leafType, equalFlag_value, tag, ready, sub_value, waiting, todo, values, job, assembleValues, next, environment,
          ft, sd, machine, arg, id_eq, comp, pair, fst, snd, lit, push, queue, Nat.unpair_pair,
          ite_true, ite_false, Nat.succ_sub_succ_eq_sub, Nat.sub_zero]
        simp only [small.eq_3, ast, Nat.unpair_pair, equalFlag_value, pair_one, ite_false, ite_true]
        simp only [compact_ast, ast_eq, cnz, ast_compact, applyTy, ite_false]
        by_cases hit : a = c <;> simp [hit, small.eq_1]

private def run (n s : Nat) : Nat := (Scalar.value step)^[n] s

private theorem run_add (a b n : Nat) : run (a+b) n = run b (run a n) := by
  rw [Nat.add_comm, run, Function.iterate_add_apply]
  rfl

private theorem run_one (n : Nat) : run 1 n = Scalar.value step n := by simp [run]

private theorem run_term (Γ : List Ty) (t : Term) (jobs vals : Nat) (waiting : jobs ≠ 0) :
    run (termFuel t) (machine (pack Γ) (queue (visit t) jobs) vals) =
      machine (pack Γ) jobs (push (small (infer Γ t)) vals) := by
  induction t generalizing jobs vals with
  | var i => rw [termFuel, run_one, visit_var Γ jobs vals i waiting]
  | k a b => rw [termFuel, run_one, visit_k _ _ _ waiting]; rfl
  | s a b c => rw [termFuel, run_one, visit_s _ _ _ waiting]; rfl
  | app f x hf hx =>
    have later : queue (visit x) (queue ready jobs) ≠ 0 := by
      unfold queue
      exact Nat.ne_of_gt ((Nat.pos_of_ne_zero waiting).trans_le
        ((Nat.right_le_pair ready jobs).trans (Nat.right_le_pair _ _)))
    have last : queue ready jobs ≠ 0 :=
      Nat.ne_of_gt ((Nat.pos_of_ne_zero waiting).trans_le (Nat.right_le_pair _ _))
    rw [termFuel, run_add, run_add, run_add, run_one, run_one, visit_app _ _ _ waiting,
      hf _ _ later, hx _ _ last, visit_assemble _ _ _ waiting]
    rfl

private def rawTerm : Scalar := sd fst
private def rawTag : Scalar := ft rawTerm
private def appFlag : Scalar := comp equalFlag (pair rawTag (lit 3))
private def rawChildren : Scalar := sd rawTerm
private def preJobs : Scalar :=
  pair (ft rawChildren) (pair (sd rawChildren) (pair (pair (lit 4) (lit 0)) (lit 2)))
private def appInitial : Scalar := pair (lit 0) (pair preJobs (ft fst))
private def boot : Scalar := dispatch appFlag initial appInitial
private def remaining : Scalar := sub snd appFlag

private def body : Scalar := comp (comp unpackType readValues)
  (comp (repeatStep step) (pair boot remaining))

def code : Code := Scalar.code body

private def afterBoot (Γ : List Ty) (t : Term) : Nat × Nat :=
  match t with
  | .app f x => (machine (pack Γ) (queue (visit f) (queue (visit x) (queue ready 2))) 0,
      termFuel f + termFuel x + 1)
  | _ => (machine (pack Γ) (queue (visit t) 2) 0, termFuel t)

private theorem boot_exact (Γ : List Ty) (t : Term) :
    Scalar.value (pair boot remaining) (request (pack Γ) t (termFuel t)) =
      Nat.pair (afterBoot Γ t).1 (afterBoot Γ t).2 := by
  cases t <;>
    simp [pair, boot, dispatch_value, remaining, initial, appInitial, appFlag, rawTag, rawTerm, preJobs,
      rawChildren, choose, comp, equalFlag_value, ft, sd, fst, snd, lit, term, request, sub_value,
      afterBoot, machine, queue, visit, ready, termFuel, Nat.add_comm, Nat.add_assoc]

private theorem iteration (Γ : List Ty) (t : Term) :
    run (afterBoot Γ t).2 (afterBoot Γ t).1 =
      machine (pack Γ) 2 (push (small (infer Γ t)) 0) := by
  have start := run_term Γ t 2 0 (by decide)
  cases t with
  | var _ => exact start
  | k _ _ => exact start
  | s _ _ _ => exact start
  | app f x =>
    have budget :
        termFuel (.app f x) = 1 + (termFuel f + termFuel x + 1) := by simp [termFuel, Nat.add_assoc]
    rw [budget, run_add, run_one, visit_app _ _ _ (by decide)] at start
    exact start

/-- Schedule the first descent before installing the recursion register.
The input and output format are shared with the preceding inference code. -/
theorem infer_exact (Γ : List Ty) (t : Term) :
    code.eval (request (pack Γ) t (termFuel t)) = Part.some (got (infer Γ t)) := by
  rw [code, Scalar.correct]
  simp only [body, comp, boot_exact, repeatStep, Nat.unpair_pair]
  change Part.some (Scalar.value unpackType (Scalar.value readValues (run _ _))) = _
  rw [iteration]
  simp [readValues, sd, ft, values, arg, fst, snd, comp, machine, push, unpack_correct]

#print axioms infer_exact
end D5.S0.Rewriting.P4InferencePrefer
