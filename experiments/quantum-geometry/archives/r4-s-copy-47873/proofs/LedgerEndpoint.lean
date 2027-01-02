import LedgerEvidence
import SCopyEndpoint
import ExactPush

set_option autoImplicit false
set_option linter.defProp false
set_option maxRecDepth 4096

namespace Roadmap45.SCopyMovement

open D5.S0.Computability
open D5.S0.Rewriting
open TypedSKSharedLoop (machine network load original source loop_run)
open TypedSKExecutableAcceptance (normalizingTarget)
open Complexity.StackSimulation (compiledController)

def captured : WordNetwork.Tape :=
  ⟨[3, 0],
    [2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 1, 2, 2, 2, 2, 1, 1, 1, 1, 2, 2, 2, 1, 2, 1, 2, 1, 1, 2, 1, 1, 2, 1, 2, 1, 2, 1, 2, 2, 1, 1, 2, 1, 1, 2, 1, 2, 2, 1, 2, 3, 3, 3, 3, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]⟩


def finalTape : Complexity.Tape := (home p105).tape.move .right

theorem original_input_identity : copyWord = Roadmap45.R4SCopy.copyWord := rfl

theorem finalTape_exact : WordNetwork.encodeTape finalTape = captured := rfl

theorem finalTape_indices : captured.left.length = 2 ∧ captured.right.length = 224 :=
  ⟨rfl,rfl⟩

theorem final_frame : finalTape.output = finalWord := rfl

theorem first_home : home p0 = source copyWord := by
  unfold home p0 start source
  simp only [pad, List.replicate_zero, List.append_nil]
  rfl

private theorem last_control : machine.code p105.c.state = .halt true :=
  (rows_exact p105.c.state).symm.trans rfl

private theorem last_two (fuel : Nat) :
    Complexity.run original (fuel+1) (home p105) =
      if fuel = 0 then none else some (true,finalTape) :=
  stop_home machine p105.c.state true last_control p105.c.registers p105.padding fuel

theorem exact_source_suffix (flight : Certified p0 p105) (fuel : Nat) :
    Complexity.run original (5931548+fuel) (source copyWord) =
      Complexity.run original fuel (home p105) := by
  have exactClock := flight.2 fuel
  rw [← first_home]
  exact exactClock

theorem full_source (flight : Certified p0 p105) (fuel : Nat) :
    Complexity.run original fuel (source copyWord) =
      if fuel < 5931550 then none else some (true,finalTape) := by
  have early := (exact_source_suffix flight 1).trans (last_two 0)
  have done := (exact_source_suffix flight 2).trans (last_two 1)
  by_cases small : fuel < 5931550
  · rw [ite_eq_left small]
    cases actual : Complexity.run original fuel (source copyWord) with
    | none => rfl
    | some out =>
      have impossible := Complexity.run_mono original (show fuel ≤ 5931549 by omega)
        (source copyWord) out actual
      rw [show Complexity.run original 5931549 (source copyWord) = none from early] at impossible
      cases impossible
  · rw [ite_eq_right small]
    exact Complexity.run_mono original (Nat.le_of_not_gt small) (source copyWord)
      (true,finalTape) done

private theorem entry :
    load copyWord = normalizingTarget.initial copyWord := by
  let a := TypedSK.Ty.atom 0
  let t := TypedSK.Term.app (.app (.app (.s a a a) (.var 1)) (.var 2))
    (.app (TypedSK.identity a) (.var 0))
  exact (TypedSKTerminal.terminal_run copyContext t).1

theorem full_word (flight : Certified p0 p105) (fuel : Nat) :
    WordNetwork.run normalizingTarget.program fuel (normalizingTarget.initial copyWord) =
      if fuel < 5931550 then none else some (.inr (true,captured)) := by
  change WordNetwork.run network fuel (normalizingTarget.initial copyWord) = _
  rw [← entry]
  have relation := (loop_run fuel copyWord).1
  rw [full_source flight fuel] at relation
  rw [relation]
  split
  · rfl
  · change some (Sum.inr (true,WordNetwork.encodeTape finalTape)) = _
    rw [finalTape_exact]

theorem full_network (flight : Certified p0 p105) (fuel : Nat) :
    WordNetwork.run network fuel (load copyWord) =
      if fuel < 5931550 then none else some (.inr (true,captured)) := by
  rw [entry]
  exact full_word flight fuel

/-- Transfer the exact early and terminal observations to the frozen R4
resource theorem without a native trace premise. -/
def resource_profile (flight : Certified p0 p105) :=
  let onTime := full_network flight 5931550
  let early := full_network flight 5931549
  let count : captured.size = 226 := rfl
  Roadmap45.R4SCopy.recorded_r4_profile captured
    Roadmap45.R4SCopy.Endpoint.actual_load_size onTime early count

#print axioms first_home
#print axioms finalTape_exact
#print axioms full_word
#print axioms resource_profile

end Roadmap45.SCopyMovement
