import Variable

set_option autoImplicit false
namespace D5.S0.Rewriting.P4Walk

open TypedSK (Ty Term)
open Nat.Partrec (Code)
open TypeFieldSequence (pack)
open P4ProofTermAST (term)
open private reindex from D5.S0.Rewriting.TypedSKProofEvidence
open P4Reindex (input result shiftVariable variable_exact)
open private shift from Variable
open private Scalar Scalar.value Scalar.code Scalar.correct arg lit fst snd comp pair dispatch
  dispatch_value repeatStep sub sub_value choose
  from D5.S0.Rewriting.TypedSKRunCode

private def push (head tail : Nat) : Nat := Nat.pair 1 (Nat.pair head tail)
private def queue (head tail : Nat) : Nat := Nat.pair head tail
private def visit (t : Term) : Nat := Nat.pair 1 (term t)

private def context (src dst : List Ty) (n : Nat) : Nat :=
  Nat.pair (Nat.pair (pack src) (pack dst)) n
private def machine (ctx todo values : Nat) : Nat := Nat.pair ctx (Nat.pair todo values)

private def sd (a : Scalar) : Scalar := comp snd a
private def ft (a : Scalar) : Scalar := comp fst a
private def top (a : Scalar) : Scalar := ft (sd a)
private def rest (a : Scalar) : Scalar := sd (sd a)
private def save (a b : Scalar) : Scalar := pair (lit 1) (pair a b)

private def todo : Scalar := ft (sd arg)
private def values : Scalar := sd (sd arg)
private def next (t v : Scalar) : Scalar := pair fst (pair t v)
private def put (v : Scalar) : Scalar := next (sd todo) (save v values)

private def job : Scalar := ft todo
private def payload : Scalar := sd job
private def tag : Scalar := ft payload
private def fields : Scalar := sd payload

private def appAST (f x : Scalar) : Scalar := pair (lit 3) (pair f x)
private def assemble : Scalar :=
  let x := top values
  let fs := rest values
  let f := top fs
  let out := dispatch x (lit 0)
    (dispatch f (lit 0) (pair (lit 1) (appAST (sd f) (sd x))))
  next (sd todo) (save out (rest fs))

private def descend : Scalar :=
  let a := pair (lit 1) (ft fields)
  let b := pair (lit 1) (sd fields)
  next (pair a (pair b (pair (lit 1) (sd todo)))) values

private def lookup (leaf : Scalar) : Scalar := comp leaf (pair fst fields)
private def task (leaf : Scalar) : Scalar :=
  choose tag (put (lookup leaf)) (choose (sub (lit 3) tag) descend (put (pair (lit 1) payload)))
private def step (leaf : Scalar) : Scalar := choose todo arg (choose (ft job) assemble (task leaf))

private theorem visit_large (b : Nat) : 2 ≤ Nat.pair 1 b := by
  cases b with
  | zero => decide
  | succ k => cases k with
    | zero => decide
    | succ k => exact (Nat.succ_le_succ (Nat.succ_le_succ (Nat.zero_le k))).trans (Nat.right_le_pair 1 _)

private theorem queue_nonzero (head tail : Nat) (h : 0 < head) : Nat.pair head tail ≠ 0 :=
  Nat.ne_of_gt (h.trans_le (Nat.left_le_pair head tail))

private theorem work_nonzero (p q : Nat) : Nat.pair (Nat.pair 1 p) q ≠ 0 :=
  queue_nonzero _ _ (by have h := visit_large p; omega)

private theorem step_app (leaf : Scalar) (ctx w v : Nat) (f x : Term) :
    Scalar.value (step leaf) (machine ctx (queue (visit (.app f x)) w) v) =
      machine ctx (queue (visit f) (queue (visit x) (queue 1 w))) v := by
  simp only [step, choose, todo, values, job, task, payload, tag, fields, descend,
    next, ft, sd, machine, ite_false,
    arg, id_eq, comp, pair, fst, snd, lit, sub_value, visit, term, Nat.unpair_pair, queue, work_nonzero]
  rfl

private theorem step_k (leaf : Scalar) (ctx w v : Nat) (a b : Ty) :
    Scalar.value (step leaf) (machine ctx (queue (visit (.k a b)) w) v) =
      machine ctx w (push (result (some (.k a b))) v) := by
  simp [step, choose, todo, values, job, task, payload, tag, put,
    next, save, ft, sd, machine, arg, comp, pair, fst, snd, lit, sub_value,
    push, visit, term, result, queue, work_nonzero]

private theorem step_s (leaf : Scalar) (ctx w v : Nat) (a b c : Ty) :
    Scalar.value (step leaf) (machine ctx (queue (visit (.s a b c)) w) v) =
      machine ctx w (push (result (some (.s a b c))) v) := by
  simp [step, choose, todo, values, job, task, payload, tag, put,
    next, save, ft, sd, machine, arg, comp, pair, fst, snd, lit, sub_value,
    push, visit, term, result, queue, work_nonzero]

private theorem one_left : (1 : Nat).unpair.1 = 0 := by decide

private theorem step_assemble (leaf : Scalar) (ctx w v : Nat) (f x : Option Term) :
    Scalar.value (step leaf) (machine ctx (queue 1 w) (push (result x) (push (result f) v))) =
      machine ctx w (push (result (do return .app (← f) (← x))) v) := by
  cases f <;> cases x <;>
    simp [step, choose, one_left, dispatch_value, todo, values, job, assemble, next, save, top,
      rest, ft, sd, machine, arg, comp, pair, fst, snd, lit, appAST, push, term,
      result, queue, queue_nonzero]

/-- One visit per node and an extra construction action for each application. -/
def termFuel : Term → Nat
  | .app f x => 1 + termFuel f + termFuel x + 1
  | .var _ => 1
  | .k _ _ => 1
  | .s _ _ _ => 1

private def run (leaf : Scalar) (n s : Nat) : Nat := (Scalar.value (step leaf))^[n] s

private theorem run_add (leaf : Scalar) (a b n : Nat) : run leaf (a+b) n = run leaf b (run leaf a n) := by
  rw [Nat.add_comm, run, Function.iterate_add_apply]
  rfl

private theorem run_one (leaf : Scalar) (n : Nat) : run leaf 1 n = Scalar.value (step leaf) n := by
  simp [run]

private def mapVariables (changeVar : Nat → Option Term) : Term → Option Term
  | .var i => changeVar i
  | .k a b => some (.k a b)
  | .s a b c => some (.s a b c)
  | .app f x => do return .app (← mapVariables changeVar f) (← mapVariables changeVar x)

private theorem step_var (leaf : Scalar) (ctx w v i : Nat) :
    Scalar.value (step leaf) (machine ctx (queue (visit (.var i)) w) v) =
      machine ctx w (push (Scalar.value leaf (Nat.pair ctx i)) v) := by
  simp [step, choose, todo, values, job, task, payload, tag, fields, lookup, put,
    next, save, ft, sd, machine, arg, comp, pair, fst, snd, lit, push, visit, term,
    queue, work_nonzero]

private theorem run_term (leaf : Scalar) (ctx : Nat) (changeVar : Nat → Option Term)
    (law : ∀ i, Scalar.value leaf (Nat.pair ctx i) = result (changeVar i))
    (t : Term) (jobs vals : Nat) :
    run leaf (termFuel t) (machine ctx (queue (visit t) jobs) vals) =
      machine ctx jobs (push (result (mapVariables changeVar t)) vals) := by
  induction t generalizing jobs vals with
  | var i =>
    rw [termFuel, run_one, step_var, law]; rfl
  | k a b => rw [termFuel, run_one, step_k]; rfl
  | s a b c => rw [termFuel, run_one, step_s]; rfl
  | app f x hf hx =>
    rw [termFuel, run_add, run_add, run_add, run_one, run_one, step_app, hf, hx,
      step_assemble]
    rfl

private theorem run_done (leaf : Scalar) (n ctx v : Nat) :
    run leaf n (machine ctx 0 v) = machine ctx 0 v := by
  have fixed : Scalar.value (step leaf) (machine ctx 0 v) = machine ctx 0 v := by
    simp [step, choose, todo, machine, ft, sd, arg, fst, snd, comp]
  exact Function.iterate_fixed fixed n

private def readValues : Scalar := top values
private def initial : Scalar := pair (ft fst) (pair (pair (pair (lit 1) (sd fst)) (lit 0)) (lit 0))

def request (ctx : Nat) (t : Term) (steps : Nat) : Nat :=
  Nat.pair (Nat.pair ctx (term t)) steps

private def walk (leaf : Scalar) : Scalar :=
  comp readValues (comp (repeatStep (step leaf)) (pair initial snd))

private theorem walk_exact (leaf : Scalar) (ctx : Nat) (changeVar : Nat → Option Term)
    (law : ∀ i, Scalar.value leaf (Nat.pair ctx i) = result (changeVar i))
    (t : Term) (steps : Nat) (enough : termFuel t ≤ steps) :
    Scalar.value (walk leaf) (request ctx t steps) =
      result (mapVariables changeVar t) := by
  have sent : Scalar.value initial (request ctx t steps) =
      machine ctx (queue (visit t) 0) 0 := by
    simp [initial, request, pair, ft, sd, fst, snd, comp, lit, machine, queue, visit]
  have computed : Scalar.value (repeatStep (step leaf))
      (Nat.pair (Scalar.value initial (request ctx t steps)) steps) =
        machine ctx 0 (push (result (mapVariables changeVar t)) 0) := by
    rw [sent]
    have trajectory : run leaf steps (machine ctx (queue (visit t) 0) 0) =
        machine ctx 0 (push (result (mapVariables changeVar t)) 0) := by
      obtain ⟨rest, rfl⟩ := Nat.exists_eq_add_of_le enough
      rw [run_add, run_term leaf ctx changeVar law t, run_done]
    simpa [repeatStep, run] using trajectory
  simp only [walk, comp, pair, snd, request, Nat.unpair_pair]
  have h := computed
  simp only [request] at h
  rw [h]
  simp [readValues, top, sd, ft, values, arg, fst, snd, comp, machine, push]

private def reindexLeaf : Scalar := comp shift (pair (ft fst) (pair snd (sd fst)))

private theorem map_reindex (src dst : List Ty) (t : Term) :
    mapVariables (fun i => reindex src dst (.var i)) t = reindex src dst t := by
  induction t with
  | var i => rfl
  | k a b => rfl
  | s a b c => rfl
  | app f x hf hx => rw [mapVariables, reindex, hf, hx]

def prepare (src dst : List Ty) (t : Term) (width steps : Nat) : Nat :=
  request (context src dst width) t steps

def shiftTree : Code := Scalar.code (walk reindexLeaf)

theorem tree_exact (src dst : List Ty) (t : Term) (width : Nat) (enough : dst.length ≤ width) :
    shiftTree.eval (prepare src dst t width (termFuel t)) =
      Part.some (result (reindex src dst t)) := by
  rw [shiftTree, Scalar.correct, prepare]
  have law (i : Nat) :
      Scalar.value reindexLeaf (Nat.pair (context src dst width) i) =
        result (reindex src dst (.var i)) := by
    have value : Scalar.value shift (input src dst i width) =
        result (reindex src dst (.var i)) := by
      apply Part.some_inj.mp
      exact (Scalar.correct shift _).symm.trans (variable_exact src dst i width enough)
    simpa only [reindexLeaf, ft, sd, fst, snd, comp, pair, context, input, Nat.unpair_pair] using value
  rw [walk_exact _ _ _ law t _ (Nat.le_refl _), map_reindex]

#print axioms tree_exact
end D5.S0.Rewriting.P4Walk
