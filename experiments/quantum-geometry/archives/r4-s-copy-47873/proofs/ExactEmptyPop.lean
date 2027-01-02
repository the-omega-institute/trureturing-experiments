import ExactPop
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false

namespace Roadmap45.SCopyMovement

open Complexity
open Complexity.StackCompiler
open Complexity.StackSimulation
  (controlEncoding compiledController main_code inspect_code_pop seek_code rewind_code
   regionTape seekedTape homeTape_region)
open Complexity.StackEncoding (homeTape before suffix tail before_length)
open private resume from ExactDelete
open private rewind_boundary_short from ExactDeleteRewind

/-- An empty pop rewinds to the original exact home tape. Its timing is
independent of the saved right suffix and its stored blank count. -/
theorem pop_empty_region (M : StackMachine.Machine) (q e z o : Fin (M.states+1))
    (k : Fin (M.stacks+1)) (op : M.code q = .pop k e z o)
    (pre : List (List Bool)) (hk : pre.length = k.val)
    (rest : List Symbol) (n extra : Nat) :
    run (compiledController M) ((2*(stackPrefix pre).length + 8)+extra)
      ⟨(controlEncoding M).encode (.main q),pad (regionTape pre (.sep::rest)) n⟩ =
    run (compiledController M) extra
      ⟨(controlEncoding M).encode (.main e),pad (regionTape pre (.sep::rest)) n⟩ := by
  let host := compiledController M
  let ec := controlEncoding M
  let body := stackPrefix pre
  let fr := body.length+1
  let rr := body.length+3
  let added := List.replicate n Symbol.blank
  let input := pad (regionTape pre (.sep::rest)) n
  let atInspect := seekedTape pre (.sep::(rest ++ added))
  have hbound : k.val+1 < M.stacks+1+1 := by have := k.isLt; omega
  let seekStart : Config (seekMachine M.stacks) := ⟨⟨k.val+1,hbound⟩,input⟩
  let rewindStart : Config rewindMachine := ⟨0,atInspect⟩
  have seekLow : run (seekMachine M.stacks) fr seekStart = none := by
    have h := seek_short M.stacks pre (by rw [hk]; exact hbound)
      [.blank] (.sep::(rest ++ added))
    simpa only [fr, body, seekStart, input, regionTape, pad, List.append_assoc,
      List.cons_append, hk] using h
  have seekHigh : run (seekMachine M.stacks) (fr+1) seekStart = some (true,atInspect) := by
    have h := seek_run M.stacks pre (by rw [hk]; exact hbound)
      [.blank] (.sep::(rest ++ added))
    simpa only [fr, body, seekStart, input, regionTape, pad, List.append_assoc,
      List.cons_append, hk, atInspect, seekedTape] using h
  have front := continue_exact (seekMachine M.stacks) host (fun phase => ec.encode (.seek q phase))
    (ec.encode (.inspect q)) (seek_code M q) fr seekStart atInspect seekLow seekHigh
    (List.cons_ne_nil _ _) ((rr+1)+extra+1)
  have goodPre : ∀ a ∈ .sep::body.reverse, a ≠ .blank := by
    intro a ha
    rcases List.mem_cons.mp ha with ha | ha
    · subst a
      decide
    · exact stackPrefix_nonblank pre a (by simpa [body] using ha)
  have rewindLow : run rewindMachine rr rewindStart = none := by
    have h := rewind_boundary_short (.sep::body.reverse) .sep (rest ++ added) []
      (by decide) goodPre
    have clock : (.sep::body.reverse).length + 2 = rr := by
      simp only [List.length_cons, List.length_reverse, rr]
    simpa only [clock, rewindStart, atInspect, seekedTape, body, List.cons_append] using h
  have rewindHigh : run rewindMachine (rr+1) rewindStart = some (true,input) := by
    have h := rewind_register_run pre .sep (rest ++ added) (by decide)
    simpa only [rewindStart, atInspect, seekedTape, rr, body, input, pad, regionTape,
      Nat.add_assoc, rewindMachine_start, List.append_assoc, List.cons_append] using h
  have nonempty : input.right ≠ [] := by
    simp [input, pad, regionTape, List.append_eq_nil_iff]
  have back := continue_exact rewindMachine host (fun phase => ec.encode (.rewind e phase))
    (ec.encode (.main e)) (rewind_code M e) rr rewindStart input rewindLow rewindHigh
    nonempty extra
  have mainRow := main_code M q input.read
  rw [op] at mainRow
  have startStep : run host (((fr+1)+((rr+1)+extra+1))+1)
      ⟨ec.encode (.main q),input⟩ =
    run host ((fr+1)+((rr+1)+extra+1))
      ⟨ec.encode (.seek q seekStart.state),input⟩ := by
    have stayed := write_read_of_nonempty input nonempty
    have first := resume (m := host) ((fr+1)+((rr+1)+extra+1))
      ⟨ec.encode (.main q),input⟩ input.read .stay (ec.encode (.seek q seekStart.state))
      mainRow
    exact first.trans (by rw [stayed]; rfl)
  have inspect : run host (((rr+1)+extra)+1) ⟨ec.encode (.inspect q),atInspect⟩ =
    run host ((rr+1)+extra) ⟨ec.encode (.rewind e 0),atInspect⟩ := by
    refine resume (m := host) _ _ .sep .stay _ ?_
    exact inspect_code_pop M q e z o k op .sep
  have clocks : (2*body.length + 8)+extra = ((fr+1)+((rr+1)+extra+1))+1 := by
    dsimp [fr,rr]
    omega
  rw [clocks]
  exact startStep.trans (front.trans (inspect.trans back))

theorem pop_empty_home (M : StackMachine.Machine) (q e z o : Fin (M.states+1))
    (k : Fin (M.stacks+1)) (op : M.code q = .pop k e z o)
    (r : StackMachine.Registers M.stacks) (empty : r k = []) (n extra : Nat) :
    run (compiledController M) ((2*(stackPrefix (before r k)).length + 8)+extra)
      ⟨(controlEncoding M).encode (.main q),pad (homeTape r) n⟩ =
    run (compiledController M) extra
      ⟨(controlEncoding M).encode (.main e),pad (homeTape r) n⟩ := by
  have shape : ∃ rest, suffix r k = .sep::rest := by
    rw [suffix, empty, List.map_nil, List.nil_append, tail]
    cases after : StackEncoding.after r k with
    | nil => exact ⟨[],rfl⟩
    | cons a b => exact ⟨a.map Symbol.bit ++ stackPrefix b ++ [.sep],rfl⟩
  obtain ⟨rest,shape⟩ := shape
  rw [homeTape_region r k, shape]
  exact pop_empty_region M q e z o k op (before r k) (before_length r k) rest n extra

#print axioms pop_empty_region
#print axioms pop_empty_home

end Roadmap45.SCopyMovement
