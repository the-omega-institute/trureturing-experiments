import WidePrefix03
set_option autoImplicit false

namespace D5.S0.Rewriting.P4Radix.Checker.Wide
open D5.S0.Computability.WordNetwork
open Nat.Partrec (Code)
open private loopCode from WideChain02
open private comp_eval from D5.S0.Rewriting.TypedSKRunCode

/-- Each node is an existing Code.comp. The two subtrees share a
construction in Lean, and are each evaluated on their own input. -/
def doubled (tickCode : Code) : Nat → Code
  | 0 => tickCode
  | h + 1 =>
    let block := doubled tickCode h
    .comp block block

def chunkCode (tickCode : Code) : List Nat → Code
  | [] => Code.id
  | [h] => doubled tickCode h
  | h :: h' :: rest => .comp (chunkCode tickCode (h' :: rest)) (doubled tickCode h)

def chunkLength (plan : List Nat) : Nat := (plan.map fun h => 2 ^ h).sum

/-- Composition needs only the current frame. The outer guard supplies no
additional restriction because evaluation of the first child already checks it. -/
theorem evaln_comp_frame (b x : Nat) (later first : Code) :
    (.comp later first : Code).evaln b x =
      (first.evaln b x).bind (later.evaln b) := by
  cases b with
  | zero => cases first <;> simp [Code.evaln]
  | succ b =>
    rw [Code.evaln.eq_7]
    by_cases h : x ≤ b
    · simp [h, Option.bind_eq_bind]
    · have no : first.evaln (b+1) x = none := by
        cases hey : first.evaln (b+1) x with
        | none => rfl
        | some y =>
          have lt := Code.evaln_bound (show y ∈ first.evaln (b+1) x from hey)
          exact (h (Nat.lt_succ_iff.mp lt)).elim
      simp [h, no]

private theorem rightId (tickCode : Code) (x : Nat) :
    (loopCode tickCode 1).eval x = tickCode.eval x := by
  simp only [loopCode, comp_eval, Code.eval_id, Part.bind_some]

private theorem id_evaln_some (x b : Nat) (hx : x < b) : Code.id.evaln b x = some x := by
  cases b with
  | zero => omega
  | succ b =>
    have ok := Nat.lt_succ_iff.mp hx
    simp [Code.id, Code.evaln, ok, Nat.pair_unpair]

private theorem rightId_evaln (tickCode : Code) (x b : Nat) :
    (loopCode tickCode 1).evaln b x = tickCode.evaln b x := by
  rw [loopCode, evaln_comp_frame, loopCode]
  cases result : tickCode.evaln b x with
  | none =>
    cases prior : Code.id.evaln b x with
    | none => rfl
    | some y =>
      have exactId := Code.evaln_sound (show y ∈ Code.id.evaln b x from prior)
      rw [Code.eval_id, Part.mem_some_iff] at exactId
      cases exactId
      exact result
  | some y =>
    rw [id_evaln_some x b (Code.evaln_bound (show y ∈ tickCode.evaln b x from result))]
    exact result

theorem loop_join (tickCode : Code) (m n x : Nat) :
    (loopCode tickCode (m+n)).eval x =
      ((loopCode tickCode m).eval x).bind ((loopCode tickCode n).eval) := by
  induction n with
  | zero =>
    rw [Nat.add_zero, loopCode]
    change (loopCode tickCode m).eval x = ((loopCode tickCode m).eval x).bind (fun y => Code.id.eval y)
    simp only [Code.eval_id, Part.bind_some_right]
  | succ n ih =>
    rw [Nat.add_succ, loopCode, comp_eval, ih]
    rw [show (loopCode tickCode (n+1)).eval = (fun y => ((loopCode tickCode n).eval y).bind (fun z => tickCode.eval z)) from rfl]
    exact Part.bind_assoc _ _ _

theorem loop_join_evaln (tickCode : Code) (m n x b : Nat) (hn : 0 < n) :
    (loopCode tickCode (m+n)).evaln b x =
      ((loopCode tickCode m).evaln b x).bind ((loopCode tickCode n).evaln b) := by
  induction n with
  | zero => omega
  | succ n ih =>
    cases n with
    | zero =>
      rw [show m + (0+1) = m+1 by omega, loopCode, evaln_comp_frame]
      exact congrArg ((loopCode tickCode m).evaln b x).bind (funext (fun y => (rightId_evaln tickCode y b).symm))
    | succ n =>
      rw [Nat.add_succ, loopCode, evaln_comp_frame, ih (by omega), Option.bind_assoc]
      exact congrArg ((loopCode tickCode m).evaln b x).bind (funext (fun y => (evaln_comp_frame b y _ _).symm))

theorem doubled_eval (tickCode : Code) (h x : Nat) :
    (doubled tickCode h).eval x = (loopCode tickCode (2^h)).eval x := by
  induction h generalizing x with
  | zero => exact (rightId tickCode x).symm
  | succ h ih =>
    rw [doubled, comp_eval, ih, Nat.pow_succ, Nat.mul_two, loop_join]
    exact congrArg (fun f : Nat → Part Nat => ((loopCode tickCode (2^h)).eval x).bind f) (funext ih)

theorem doubled_evaln (tickCode : Code) (h x b : Nat) :
    (doubled tickCode h).evaln b x = (loopCode tickCode (2^h)).evaln b x := by
  induction h generalizing x with
  | zero => exact (rightId_evaln tickCode x b).symm
  | succ h ih =>
    rw [doubled, evaln_comp_frame, ih x, Nat.pow_succ, Nat.mul_two,
      loop_join_evaln _ _ _ _ _ (by positivity)]
    exact congrArg ((loopCode tickCode (2^h)).evaln b x).bind (funext ih)

theorem chunk_eval (tickCode : Code) (plan : List Nat) (x : Nat) :
    (chunkCode tickCode plan).eval x = (loopCode tickCode (chunkLength plan)).eval x := by
  induction plan generalizing x with
  | nil => rfl
  | cons h tail ih =>
    cases tail with
    | nil => simpa only [chunkCode, chunkLength, List.map_cons, List.map_nil, List.sum_cons,
        List.sum_nil, Nat.add_zero] using doubled_eval tickCode h x
    | cons h' rest =>
      change (.comp (chunkCode tickCode (h' :: rest)) (doubled tickCode h) : Code).eval x =
        (loopCode tickCode (2^h + chunkLength (h' :: rest))).eval x
      rw [comp_eval, doubled_eval, loop_join]
      exact congrArg ((loopCode tickCode (2^h)).eval x).bind (funext ih)

theorem chunk_evaln (tickCode : Code) (plan : List Nat) (x b : Nat) :
    (chunkCode tickCode plan).evaln b x = (loopCode tickCode (chunkLength plan)).evaln b x := by
  induction plan generalizing x with
  | nil => rfl
  | cons h tail ih =>
    cases tail with
    | nil => simpa only [chunkCode, chunkLength, List.map_cons, List.map_nil, List.sum_cons,
        List.sum_nil, Nat.add_zero] using doubled_evaln tickCode h x b
    | cons h' rest =>
      have hn : 0 < chunkLength (h' :: rest) := by
        change 0 < 2^h' + chunkLength rest
        positivity
      change (.comp (chunkCode tickCode (h' :: rest)) (doubled tickCode h) : Code).evaln b x =
        (loopCode tickCode (2^h + chunkLength (h' :: rest))).evaln b x
      rw [evaln_comp_frame, doubled_evaln, loop_join_evaln _ _ _ _ _ hn]
      exact congrArg ((loopCode tickCode (2^h)).evaln b x).bind (funext ih)

theorem chunk_exact (net : Program 4008) (d : Nat) (plan : List Nat)
    (c : Config) (h : Six.fits d c.tape) :
    (chunkCode (step net d) plan).eval (Six.start d c) =
      Part.some (Six.observe d (trace net d (chunkLength plan) c)) := by
  rw [chunk_eval, loop_exact net d _ c h]

#print axioms chunk_eval
#print axioms chunk_evaln
#print axioms chunk_exact
end D5.S0.Rewriting.P4Radix.Checker.Wide
