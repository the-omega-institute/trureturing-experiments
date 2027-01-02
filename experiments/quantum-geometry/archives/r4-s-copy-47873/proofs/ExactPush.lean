import ExactPop
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false

namespace Roadmap45.SCopyMovement

open Complexity
open Complexity.StackCompiler
open Complexity.StackSimulation
  (compiledController controlEncoding main_code_push pushStart push_code regionTape
   homeTape_region homeTape_set_region)
open Complexity.StackEncoding (homeTape before suffix suffix_nonblank before_length)
open private sequence_exact rewind_boundary_short from ExactDeleteRewind
open private resume from ExactDelete

theorem insert_first_padded (first carry : Symbol) (left right : List Symbol)
    (good : ∀ a ∈ right, a ≠ .blank) (n : Nat) :
    run (insertMachine first) (right.length+1)
      ⟨symbolState carry, pad ⟨left,right⟩ n⟩ = none ∧
    run (insertMachine first) (right.length+2)
      ⟨symbolState carry, pad ⟨left,right⟩ n⟩ =
      some (true, pad (insertedTape carry left right) (n-1)) := by
  induction right generalizing left carry with
  | nil =>
    cases n with
    | zero => simp [run, insertMachine, Tape.read, Tape.write, Tape.move, pad, insertedTape]
    | succ n => simp [run, insertMachine, Tape.read, Tape.write, Tape.move, pad, insertedTape,
        List.replicate_succ]
  | cons a rest ih =>
    have nonblank : a ≠ .blank := good a (by simp)
    have restGood : ∀ s ∈ rest, s ≠ .blank := fun s hs => good s (by simp [hs])
    have h := ih a (carry :: left) restGood
    simpa [run, insertMachine, Tape.read, Tape.write, Tape.move, pad, insertedTape,
      nonblank, Nat.add_assoc] using h

#print axioms insert_first_padded


theorem insert_rewind_first_padded (carry : Symbol) (left right back : List Symbol)
    (hc : carry ≠ .blank) (hl : ∀ a ∈ left, a ≠ .blank)
    (hr : ∀ a ∈ right, a ≠ .blank) (n : Nat) :
    let input : Config (insertRewindMachine carry) :=
      ⟨(insertRewindMachine carry).start, pad ⟨left ++ .blank :: back, right⟩ n⟩
    let spent := (right.length+2) + (left.length+right.length+2)
    run (insertRewindMachine carry) spent input = none ∧
      run (insertRewindMachine carry) (spent+1) input =
        some (true, pad ⟨.blank :: back, left.reverse ++ carry :: right⟩ (n-1)) := by
  let insert := insertMachine carry
  let input := pad ⟨left ++ .blank :: back, right⟩ n
  let ti := insertedTape carry left right
  obtain ⟨allLeft, head, headNotBlank, ri⟩ := insertedTape_nonblank carry left right hc hl hr
  have contents : ti.left.reverse ++ [head] = left.reverse ++ carry :: right := by
    change (insertedTape carry left right).right = [head] at ri
    rw [← ri]
    exact insertedTape_contents carry left right
  have sizeLeft : ti.left.length = left.length + right.length :=
    insertedTape_left_length carry left right
  let middle : Tape := ⟨ti.left ++ .blank :: back, head :: List.replicate (n-1) .blank⟩
  have firstExact := insert_first_padded carry carry (left ++ .blank :: back) right hr n
  have firstShort : run insert (right.length+1) ⟨insert.start,input⟩ = none :=
    firstExact.1
  have firstStop : run insert (right.length+2) ⟨insert.start,input⟩ = some (true,middle) := by
    simpa only [insert, input, middle, ti, insertMachine, insertedTape_append_left,
      pad, ri, List.singleton_append] using firstExact.2
  have rewShort := rewind_boundary_short ti.left head (List.replicate (n-1) .blank)
    back headNotBlank allLeft
  have rewStop := rewind_boundary_run ti.left head (List.replicate (n-1) .blank)
    back headNotBlank allLeft
  change run (sequenceMachine insert rewindMachine)
    ((right.length+2)+(left.length+right.length+2))
    ⟨sequenceLeft insert rewindMachine insert.start,input⟩ = none ∧
    run (sequenceMachine insert rewindMachine)
      (((right.length+2)+(left.length+right.length+2))+1)
      ⟨sequenceLeft insert rewindMachine insert.start,input⟩ = _
  have step (fuel : Nat) := sequence_exact insert rewindMachine (right.length+1)
    ⟨insert.start,input⟩ middle firstShort firstStop (List.cons_ne_nil _ _) fuel
  constructor
  · rw [step]
    change run rewindMachine (left.length+right.length+2) ⟨0,middle⟩ = none
    rw [← sizeLeft]
    exact rewShort
  · rw [Nat.add_assoc, step]
    have shape : ti.left.reverse ++ head :: List.replicate (n-1) .blank =
        (left.reverse ++ carry :: right) ++ List.replicate (n-1) .blank := by
      rw [← contents, List.append_assoc, List.singleton_append]
    change run rewindMachine (left.length+right.length+3) ⟨0,middle⟩ = _
    rw [← sizeLeft]
    simpa only [pad, shape] using rewStop

#print axioms insert_rewind_first_padded


theorem push_region (M : StackMachine.Machine) (q next : Fin (M.states+1))
    (k : Fin (M.stacks+1)) (b : Bool) (op : M.code q = .push k b next)
    (pre : List (List Bool)) (hk : pre.length = k.val)
    (right : List Symbol) (good : ∀ a ∈ right, a ≠ .blank)
    (hne : right ≠ []) (n extra : Nat) :
    run (compiledController M)
      ((2*((stackPrefix pre).length+1+right.length)+7)+extra)
      ⟨(controlEncoding M).encode (.main q),pad (regionTape pre right) n⟩ =
    run (compiledController M) extra
      ⟨(controlEncoding M).encode (.main next),pad (regionTape pre (.bit b::right)) (n-1)⟩ := by
  let seek := seekMachine M.stacks
  let insert := insertRewindMachine (.bit b)
  let macroMachine := pushMachine M.stacks b
  let input := pad (regionTape pre right) n
  let output := pad (regionTape pre (.bit b::right)) (n-1)
  let body := stackPrefix pre
  let endpoint := Complexity.StackSimulation.seekedTape pre (right ++ List.replicate n .blank)
  have fits : pre.length+1 < M.stacks+1+1 := by rw [hk]; have := k.isLt; omega
  let seekAt : Config seek := ⟨⟨pre.length+1,fits⟩,input⟩
  let start : Config macroMachine := ⟨pushStart M k b,input⟩
  let rightStart : Config insert := ⟨insert.start,endpoint⟩
  let here := body.length+1
  let there := (right.length+2) + (body.length+1+right.length+2)
  have seekLow : run seek here seekAt = none := by
    simpa only [seek, here, body, seekAt, input, pad, regionTape, List.append_assoc,
      List.cons_append] using seek_short M.stacks pre fits [.blank] (right ++ List.replicate n .blank)
  have seekHigh : run seek (here+1) seekAt = some (true,endpoint) := by
    simpa only [seek, here, body, seekAt, input, pad, regionTape, List.append_assoc,
      List.cons_append, endpoint, Complexity.StackSimulation.seekedTape]
      using seek_run M.stacks pre fits [.blank] (right ++ List.replicate n .blank)
  have endpointNE : endpoint.right ≠ [] := by
    intro missing
    have both : right ++ List.replicate n .blank = [] := missing
    exact hne (List.append_eq_nil_iff.mp both).1
  have leftgood : ∀ a ∈ .sep :: body.reverse, a ≠ .blank := by
    intro a ha
    rcases List.mem_cons.mp ha with ha | ha
    · subst a; decide
    · exact stackPrefix_nonblank pre a (by simpa [body] using ha)
  have ins := insert_rewind_first_padded (.bit b) (.sep::body.reverse) right []
    (by simp) leftgood good n
  have ntime : (.sep :: body.reverse).length + right.length + 2 =
      body.length+1+right.length+2 := by simp
  have after (fuel : Nat) : run macroMachine ((here+1)+fuel) start =
      run insert fuel rightStart := by
    have first := sequence_exact seek insert here seekAt endpoint seekLow seekHigh endpointNE fuel
    have startEq : start = ⟨sequenceLeft seek insert seekAt.state,input⟩ := by
      simp only [start, seekAt, pushStart, seek, insert, hk]
    rw [startEq]
    exact first
  have insLow : run insert there rightStart = none := by
    simpa only [insert, there, ntime, rightStart, endpoint, Complexity.StackSimulation.seekedTape,
      pad, List.append_assoc, List.cons_append] using ins.1
  have insHigh : run insert (there+1) rightStart = some (true,output) := by
    simpa only [insert, there, ntime, rightStart, endpoint, Complexity.StackSimulation.seekedTape,
      pad, List.append_assoc, List.cons_append, output, regionTape, List.reverse_cons,
      List.reverse_reverse, List.singleton_append, List.nil_append] using ins.2
  let spent := 2*(body.length+1+right.length)+5
  have htime : spent = (here+1)+there := by dsimp [spent, here, there]; omega
  have macroLow : run macroMachine spent start = none := by
    rw [htime, after]
    exact insLow
  have macroHigh : run macroMachine (spent+1) start = some (true,output) := by
    rw [htime, Nat.add_assoc, after]
    exact insHigh
  have outputNE : output.right ≠ [] := by
    simp [output, pad, regionTape, List.append_eq_nil_iff]
  have tail := continue_exact macroMachine (compiledController M)
    (fun phase => (controlEncoding M).encode (.push next b phase))
    ((controlEncoding M).encode (.main next)) (push_code M next b)
    spent start output macroLow macroHigh outputNE extra
  have simTime : (2*(body.length+1+right.length)+7)+extra = ((spent+1)+extra)+1 := by
    dsimp [spent]
    omega
  have unchanged : input.write input.read = input := by
    apply write_read_of_nonempty
    simp [input, pad, regionTape, List.append_eq_nil_iff]
  change run (compiledController M) ((2*(body.length+1+right.length)+7)+extra) _ = _
  rw [simTime]
  have initialTick := resume (m := compiledController M) ((spent+1)+extra)
    ⟨(controlEncoding M).encode (.main q),input⟩ input.read .stay
    ((controlEncoding M).encode (.push next b (pushStart M k b)))
    (main_code_push M q next k b op input.read)
  rw [unchanged, Tape.move] at initialTick
  refine initialTick.trans ?_
  exact tail

theorem push_home (M : StackMachine.Machine) (q next : Fin (M.states+1))
    (k : Fin (M.stacks+1)) (b : Bool) (op : M.code q = .push k b next)
    (r : StackMachine.Registers M.stacks) (n extra : Nat) :
    run (compiledController M)
      ((2*((stackPrefix (before r k)).length+1+(suffix r k).length)+7)+extra)
      ⟨(controlEncoding M).encode (.main q),pad (homeTape r) n⟩ =
    run (compiledController M) extra
      ⟨(controlEncoding M).encode (.main next),
        pad (homeTape (StackMachine.set r k (b::r k))) (n-1)⟩ := by
  have h : suffix r k ≠ [] := by simp [suffix, Complexity.StackEncoding.tail, List.append_eq_nil_iff]
  rw [homeTape_region r k, homeTape_set_region]
  exact push_region M q next k b op (before r k) (before_length r k)
    (suffix r k) (suffix_nonblank r k) h n extra

#print axioms push_region
#print axioms push_home

end Roadmap45.SCopyMovement
