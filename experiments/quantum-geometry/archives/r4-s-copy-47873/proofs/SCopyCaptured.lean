import SCopyEndpoint

set_option autoImplicit false
set_option maxRecDepth 4096

namespace Roadmap45.R4SCopy.Captured

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open TypedSKCodec (decodeInput)
open TypedSKSharedLoop (network load)
open Roadmap45.R4SCopy
open Roadmap45.R4SCopy.Endpoint

def captured : Tape :=
  ⟨[3, 0],
    [2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 1, 2, 2, 2, 2, 1, 1, 1, 1, 2, 2, 2, 1, 2, 1, 2, 1, 1, 2, 1, 1, 2, 1, 2, 1, 2, 1, 2, 2, 1, 1, 2, 1, 1, 2, 1, 2, 2, 1, 2, 3, 3, 3, 3, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]⟩

def pre : Config := ⟨1275, captured⟩

theorem captured_cells : captured.left.length = 2 ∧ captured.right.length = 224 ∧
    captured.size = 226 := ⟨rfl, rfl, rfl⟩

theorem captured_frame :
    (decodeTape captured).map (·.output) = some finalWord ∧
      ((decodeTape captured).bind (fun t => decodeInput t.output)) = some (copyContext, normal) := by
  constructor
  · rfl
  · change decodeInput finalWord = some (copyContext, normal)
    exact TypedSKCodec.decodeInput_encodeInput copyContext normal

/-- Only the run-reachability and halt facts are trace premises. The actual
terminal split and its exact parsed frame have already been checked. -/
def checked_profile
    (reached : follow 5931549 (load copyWord) = some pre)
    (stopped : tick network pre = .halt true captured) :=
  profile_of_endpoint pre captured reached stopped captured_cells.2.2

#print axioms captured_cells
#print axioms captured_frame
#print axioms checked_profile

end Roadmap45.R4SCopy.Captured
