import ExactDeleteRewind
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false

namespace Roadmap45.SCopyMovement

open Complexity
open Complexity.StackCompiler
open Complexity.StackSimulation
  (controlEncoding compiledController compileOp main_code inspect_code_pop seek_code delete_code
   regionTape seekedTape homeTape_region homeTape_set_region)
open Complexity.StackEncoding (homeTape before suffix tail suffix_nonblank before_length)
open private resume from ExactDelete

theorem seek_short (register : Nat) (prior : List (List Bool))
    (bound : prior.length+1 < register+1+1) (left right : List Symbol) :
    run (seekMachine register) ((stackPrefix prior).length+1)
      ⟨⟨prior.length+1,bound⟩,⟨left,stackPrefix prior ++ .sep::right⟩⟩ = none := by
  induction prior generalizing left with
  | nil => rfl
  | cons bits rest ih =>
    have hr : rest.length+1 < register+1+1 := by simp at bound; omega
    have q0 : (⟨rest.length+1,hr⟩ : Fin (register+1+1)) ≠ 0 := by
      intro h
      have v := congrArg Fin.val h
      simp at v
    have q1 : (⟨(bits::rest).length+1,bound⟩ : Fin (register+1+1)) ≠ 0 := by
      intro h
      have v := congrArg Fin.val h
      simp at v
    have skip := seek_bits_run register ⟨rest.length+1,hr⟩ q0 bits
      (.sep::left) (stackPrefix rest ++ .sep::right) ((stackPrefix rest).length+1)
    have clock : (stackPrefix (bits::rest)).length + 1 =
        (bits.length + ((stackPrefix rest).length+1))+1 := by
      simp [stackPrefix]
      omega
    rw [clock]
    simp only [stackPrefix, List.cons_append, List.append_assoc]
    rw [seek_separator_run register _ q1]
    exact skip.trans (ih hr ((bits.map Symbol.bit).reverse ++ .sep::left))

/-- A successful bit pop consumes the exact frozen controller path. The
returned stack contents and the remaining explicit right blank count are
fixed independently of the payload it later reads. -/
theorem pop_bit_region (M : StackMachine.Machine) (q e z o : Fin (M.states+1))
    (k : Fin (M.stacks+1)) (op : M.code q = .pop k e z o)
    (pre : List (List Bool)) (hk : pre.length = k.val)
    (bit : Bool) (rest : List Symbol) (good : ∀ a ∈ rest, a ≠ .blank) (n extra : Nat) :
    run (compiledController M)
      ((2*(stackPrefix pre).length + 4*rest.length + 13)+extra)
      ⟨(controlEncoding M).encode (.main q),pad (regionTape pre (.bit bit::rest)) n⟩ =
    run (compiledController M) extra
      ⟨(controlEncoding M).encode (.main (if bit then o else z)),
        pad (regionTape pre rest) (max 2 (n+1))⟩ := by
  let host := compiledController M
  let ec := controlEncoding M
  let dst := if bit then o else z
  let body := stackPrefix pre
  let fr := (body.length+1)
  let dr := (body.length+4*rest.length+8)
  let added := List.replicate n Symbol.blank
  let input := pad (regionTape pre (.bit bit::rest)) n
  let atInspect := seekedTape pre (.bit bit::(rest ++ added))
  let output := pad (regionTape pre rest) (max 2 (n+1))
  have hbound : k.val+1 < M.stacks+1+1 := by have := k.isLt; omega
  let seekStart : Config (seekMachine M.stacks) := ⟨⟨k.val+1,hbound⟩,input⟩
  let delStart : Config deleteRewindMachine := ⟨deleteRewindMachine.start,atInspect⟩
  have seekLow : run (seekMachine M.stacks) fr seekStart = none := by
    have h := seek_short M.stacks pre (by rw [hk]; exact hbound)
      [.blank] (.bit bit::(rest ++ added))
    simpa only [fr, body, seekStart, input, regionTape, pad, List.append_assoc,
      List.cons_append, hk] using h
  have seekHigh : run (seekMachine M.stacks) (fr+1) seekStart = some (true,atInspect) := by
    have h := seek_run M.stacks pre (by rw [hk]; exact hbound)
      [.blank] (.bit bit::(rest ++ added))
    simpa only [fr, body, seekStart, input, regionTape, pad, List.append_assoc,
      List.cons_append, hk, atInspect, seekedTape] using h
  have front := continue_exact (seekMachine M.stacks) host (fun phase => ec.encode (.seek q phase))
    (ec.encode (.inspect q)) (seek_code M q) fr seekStart atInspect seekLow seekHigh
    (List.cons_ne_nil _ _) ((dr+1)+extra+1)
  have goodPre : ∀ a ∈ .sep :: body.reverse, a ≠ .blank := by
    intro a ha
    rcases List.mem_cons.mp ha with ha | ha
    · subst a
      decide
    · exact stackPrefix_nonblank pre a (by simpa [body] using ha)
  have del := delete_rewind_padded (.bit bit) (.sep::body.reverse) rest
    (List.cons_ne_nil _ _) goodPre good n
  have deleteClock : (.sep::body.reverse).length + 4*rest.length + 7 = dr := by
    dsimp [dr]
    simp only [List.length_cons, List.length_reverse]
    omega
  have deleteClockNext : (.sep::body.reverse).length + 4*rest.length + 8 = dr+1 := by
    omega
  have delLow : run deleteRewindMachine dr delStart = none := by
    simpa only [deleteClock, delStart, atInspect, seekedTape, List.cons_append] using del.1
  have delHigh : run deleteRewindMachine (dr+1) delStart = some (true,output) := by
    simpa only [deleteClockNext, delStart, atInspect, seekedTape, List.cons_append,
      List.reverse_cons, List.reverse_reverse, List.singleton_append, List.nil_append,
      output, pad, regionTape, List.append_assoc] using del.2
  have back := continue_exact deleteRewindMachine host (fun phase => ec.encode (.delete dst phase))
    (ec.encode (.main dst)) (delete_code M dst) dr delStart output delLow delHigh
    (by simp [output, pad, regionTape, List.append_eq_nil_iff]) extra
  have mainRow :=
    main_code M q input.read
  rw [op] at mainRow
  have startStep : run host (((fr+1)+((dr+1)+extra+1))+1)
      ⟨ec.encode (.main q),input⟩ =
    run host ((fr+1)+((dr+1)+extra+1))
      ⟨ec.encode (.seek q seekStart.state),input⟩ := by
    have stayed : input.write input.read = input := by
      apply write_read_of_nonempty
      simp [input, pad, regionTape, List.append_eq_nil_iff]
    have first := resume (m := host) ((fr+1)+((dr+1)+extra+1))
      ⟨ec.encode (.main q),input⟩ input.read .stay (ec.encode (.seek q seekStart.state))
      mainRow
    exact first.trans (by rw [stayed]; rfl)
  have inspectRow := inspect_code_pop M q e z o k op (.bit bit)
  have inspect : run host (((dr+1)+extra)+1) ⟨ec.encode (.inspect q),atInspect⟩ =
    run host ((dr+1)+extra) ⟨ec.encode (.delete dst deleteRewindMachine.start),atInspect⟩ := by
    refine resume (m := host) _ _ (.bit bit) .stay _ ?_
    exact inspectRow
  have clocks : (2*body.length + 4*rest.length + 13)+extra =
      ((fr+1)+((dr+1)+extra+1))+1 := by
    dsimp [fr,dr]
    omega
  rw [clocks]
  exact startStep.trans (front.trans (inspect.trans back))

theorem pop_bit_home (M : StackMachine.Machine) (q e z o : Fin (M.states+1))
    (k : Fin (M.stacks+1)) (op : M.code q = .pop k e z o)
    (r : StackMachine.Registers M.stacks) (bit : Bool) (bits : List Bool)
    (ht : r k = bit::bits) (n extra : Nat) :
    run (compiledController M)
      ((2*(stackPrefix (before r k)).length + 4*(suffix r k).tail.length + 13)+extra)
      ⟨(controlEncoding M).encode (.main q),pad (homeTape r) n⟩ =
    run (compiledController M) extra
      ⟨(controlEncoding M).encode (.main (if bit then o else z)),
       pad (homeTape (StackMachine.set r k bits)) (max 2 (n+1))⟩ := by
  let right := bits.map Symbol.bit ++ tail r k
  have s : suffix r k = .bit bit::right := by simp [suffix, ht, right]
  have good : ∀ a ∈ right, a ≠ .blank :=
    fun a ha => suffix_nonblank r k a (by rw [s]; exact List.mem_cons_of_mem _ ha)
  rw [homeTape_region r k, s, homeTape_set_region]
  exact pop_bit_region M q e z o k op (before r k) (before_length r k) bit right good n extra

#print axioms pop_bit_region
#print axioms pop_bit_home

end Roadmap45.SCopyMovement
