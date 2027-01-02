import SCopy

set_option autoImplicit false

namespace Roadmap45.R4SCopy.Endpoint

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open TypedSKCodec (encodeInput decodeInput)
open TypedSKSharedLoop (network load)
open TypedSKExecutableAcceptance (normalizingTarget)
open Roadmap45.R4SCopy

/-- Inspect exactly the continuing ticks of the real table. An earlier halt
or fault rejects the recorded cutoff. -/
def follow : Nat → Config → Option Config
  | 0, c => some c
  | n + 1, c =>
    match tick network c with
    | .next next => follow n next
    | _ => none

private theorem follow_sound {n : Nat} {c last : Config}
    (seen : follow n c = some last) : Advances network n c last := by
  induction n generalizing c with
  | zero => cases Option.some.inj seen; exact .zero _
  | succ n ih =>
    cases h : tick network c with
    | next d => exact .more h (ih (by simpa only [follow, h] using seen))
    | halt b tape => simp only [follow, h, reduceCtorEq] at seen
    | invalid fault => simp only [follow, h, reduceCtorEq] at seen

private theorem run_after {n : Nat} {c last : Config}
    (path : Advances network n c last) (extra : Nat) :
    run network (n + extra) c = run network extra last := by
  induction path with
  | zero => simp
  | more h _ ih => simpa only [Nat.succ_add, run, h] using ih

private theorem five_registers (word : List Bool) :
    @Complexity.StackEncoding.registersList 4
      (fun j : Fin 5 => if j = 0 then word else []) = [word, [], [], [], []] := by
  simp [Complexity.StackEncoding.registersList, List.ofFn_succ]

theorem actual_load_size : (load copyWord).tape.size = 151 := by
  have home := (TypedSKTerminal.terminal_run copyContext copyTerm).1
  unfold TypedSKTerminal.Home at home
  change (load (encodeInput copyContext copyTerm)).tape.size = 151
  have wordSize : (encodeInput copyContext copyTerm).length = 144 := source_shape.1
  rw [home]
  simp only [Tape.size, encodeTape, Complexity.StackEncoding.homeTape,
    Complexity.StackEncoding.encodeRegisters, five_registers, List.length_map,
    Complexity.StackCompiler.stackPrefix, List.length_cons, List.length_append,
    List.length_nil, wordSize]

/-- Apply the exact R4 profile to the endpoint from a single execution of
the real table. Fuel 0 and 1 at the endpoint supply the two cutoffs. -/
def profile_of_endpoint (c : Config) (out : Tape)
    (seen : follow 5931549 (load copyWord) = some c)
    (stop : tick network c = .halt true out) (outSize : out.size = 226) :=
  let path := follow_sound seen
  have short : run network 5931549 (load copyWord) = none := by
    exact (run_after path 0).trans rfl
  have returned : run network 5931550 (load copyWord) = some (.inr (true, out)) := by
    exact (run_after path 1).trans (by rw [run, stop])
  recorded_r4_profile out actual_load_size returned short outSize

#print axioms profile_of_endpoint
#print axioms actual_load_size

end Roadmap45.R4SCopy.Endpoint
