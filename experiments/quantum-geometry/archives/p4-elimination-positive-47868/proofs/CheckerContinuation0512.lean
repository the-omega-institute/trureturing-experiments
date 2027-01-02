import CheckerContinuationKernel
import CheckerDictionary0001
set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.CheckerContinuation
open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSKExecutableAcceptance (checkingTarget)
open RandomAccessTape (IndexedAdvances)
open CheckerPrefix
def snap512 : Snapshot := (76,161,[1,1,1,1,1,1,1,1,1,1,2,2,2,2,1,1,1,1,1,1,2,1,1,1,1,1,1,1,1,1,1,1,2,3,0],[2,2,2,2,1,2,1,2,1,1,2,1,1,2,1,2,3,3,3,3,3,3,3,3,0,0])
private def moves512 : List CertifiedMove := [
  m39_1,  m46_1,  m36_1,  m39_1,  m46_1,  m36_1,  m39_1,  m46_1,  m36_1,  m39_1,  m46_1,  m36_1,
  m39_1,  m46_1,  m36_1,  m39_1,  m46_1,  m36_1,  m39_1,  m46_1,  m36_1,  m39_2,  m47_1,  m36_2,
  m39_1,  m46_2,  m36_1,  m39_1,  m46_1,  m36_1,  m39_1,  m46_1,  m36_1,  m39_1,  m46_1,  m36_1,
  m39_1,  m46_1,  m36_1,  m39_1,  m46_1,  m36_1,  m39_2,  m47_1,  m36_2,  m39_2,  m47_2,  m36_2,
  m39_2,  m47_2,  m36_2,  m39_2,  m47_2,  m36_2,  m39_1,  m46_2,  m36_1,  m39_1,  m46_1,  m36_1,
  m39_1,  m46_1,  m36_1,  m39_1,  m46_1,  m36_1,  m39_1,  m46_1,  m36_1,  m39_1,  m46_1,  m36_1,
  m39_1,  m46_1,  m36_1,  m39_1,  m46_1,  m36_1,  m39_1,  m46_1,  m36_1,  m39_1,  m46_1,  m36_1,
  m39_2,  m47_1,  m36_2,  m39_2,  m47_2,  m36_2,  m39_2,  m47_2,  m36_2,  m39_2,  m47_2,  m36_2,
  m39_1,  m46_2,  m36_1,  m39_2,  m47_1,  m36_2,  m39_1,  m46_2,  m36_1,  m39_2,  m47_1,  m36_2,
  m39_1,  m46_2,  m36_1,  m39_1,  m46_1,  m36_1,  m39_2,  m47_1,  m36_2,  m39_1,  m46_2,  m36_1,
  m39_1,  m46_1,  m36_1,  m39_2,  m47_1,  m36_2,  m39_1,  m46_2,  m36_1,  m39_2,  m47_1,  m36_2,
  m39_3,  m48_2,  m36_3,  m39_3,  m48_3,  m36_3,  m39_3,  m48_3,  m36_3,  m39_3,  m48_3,  m36_3,
  m39_3,  m48_3,  m36_3,  m39_3,  m48_3,  m36_3,  m39_3,  m48_3,  m36_3,  m39_3,  m48_3,  m36_3,
  m39_0,  m45_3,  m51_0,  m54_0,  m57_3,  m60_3,  m60_3,  m60_3,  m60_3,  m60_3,  m60_3,  m60_3,
  m60_3,  m60_2,  m60_1,  m60_2,  m60_1,  m60_1,  m60_2,  m60_1,  m60_1,  m60_2,  m60_1,  m60_2,
  m60_1,  m60_2,  m60_2,  m60_2,  m60_2,  m60_1,  m60_1,  m60_1,  m60_1,  m60_1,  m60_1,  m60_1,
  m60_1,  m60_1,  m60_1,  m60_2,  m60_2,  m60_2,  m60_2,  m60_1,  m60_1,  m60_1,  m60_1,  m60_1,
  m60_1,  m60_2,  m60_1,  m60_1,  m60_1,  m60_1,  m60_1,  m60_1,  m60_1,  m60_1,  m60_1,  m60_1,
  m60_1,  m60_2,  m60_3,  m60_0,  m63_3,  m66_3,  m71_3,  m76_2,  m76_1,  m76_1,  m76_1,  m76_1,
  m76_1,  m76_1,  m76_1,  m76_1,  m76_1,  m76_1,  m76_1,  m76_2,  m76_1,  m76_1,  m76_1,  m76_1,
  m76_1,  m76_1,  m76_2,  m76_2,  m76_2,  m76_2,  m76_1,  m76_1,  m76_1,  m76_1,  m76_1,  m76_1,
  m76_1,  m76_1,  m76_1,  m76_1
]
private theorem computed512 : check snap256 (moves512.map Subtype.val) = some snap512 := by
  decide +kernel
theorem path256to512 :
    IndexedAdvances checkingTarget.program 256 snap256.state snap256.window snap512.state snap512.window :=
  verify _ _ _ computed512
theorem through512 :
    IndexedAdvances checkingTarget.program 256 snap256.state snap256.window snap512.state snap512.window := path256to512
#print axioms through512
end Roadmap45.CheckerContinuation
