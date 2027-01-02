import CheckerPrefixRows
set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.CheckerPrefix
open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSKExecutableAcceptance (checkingTarget)
open RandomAccessTape (IndexedAdvances)
def snap0 : Snapshot := (0,128,[],[2,2,1,1,1,1,1,1,1,1,1,1,1,2,1,1,1,1,1,1,2,2,2,2,1,1,1,1,1,1,1,1,1,1,2,2,2,2,1,2,1,2,1,1,2,1,1,2,1,2])
def snap32 : Snapshot := (2,158,[1,1,1,1,1,1,2,2,2,2,1,1,1,1,1,1,2,1,1,1,1,1,1,1,1,1,1,1,2,2,3],[1,1,1,1,2,2,2,2,1,2,1,2,1,1,2,1,1,2,1,2])
private def rows : List Row := [
  .r0_2,  .r1_0,  .r2_2,  .r2_2,  .r2_1,  .r2_1,  .r2_1,  .r2_1,
  .r2_1,  .r2_1,  .r2_1,  .r2_1,  .r2_1,  .r2_1,  .r2_1,  .r2_2,
  .r2_1,  .r2_1,  .r2_1,  .r2_1,  .r2_1,  .r2_1,  .r2_2,  .r2_2,
  .r2_2,  .r2_2,  .r2_1,  .r2_1,  .r2_1,  .r2_1,  .r2_1,  .r2_1
]
private theorem computation : check snap0 (rows.map Row.move) = some snap32 := by
  decide +kernel
theorem block0to32 :
    IndexedAdvances checkingTarget.program 32 snap0.state snap0.window snap32.state snap32.window := by
  exact checked _ _ _ (fun m hm => by
    obtain ⟨r,_,rfl⟩ := List.mem_map.mp hm
    exact r.valid) computation
open Roadmap45.IndexedWindow (initialWindow)
open Roadmap45.IndexedWindow.K2Witness (seed)
open Roadmap45.LoadedCap (bits)

theorem startState : (checkingTarget.initial bits).state = snap0.state := seed.2.1

theorem startWindow : initialWindow bits = snap0.window := by
  unfold initialWindow Snapshot.window
  rw [seed.2.2.1]
  rfl

theorem initialTo32 :
    IndexedAdvances checkingTarget.program 32 (checkingTarget.initial bits).state
      (initialWindow bits) snap32.state snap32.window := by
  rw [startState, startWindow]
  exact block0to32

#print axioms initialTo32
#print axioms block0to32
end Roadmap45.CheckerPrefix
