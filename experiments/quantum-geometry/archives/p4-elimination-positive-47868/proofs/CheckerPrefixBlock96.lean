import CheckerPrefixBlock32
set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.CheckerPrefix
open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSKExecutableAcceptance (checkingTarget)
open RandomAccessTape (IndexedAdvances)
def snap256 : Snapshot := (39,134,[1,1,1,1,1,2,3,0],[1,1,1,1,1,1,1,2,1,1,1,1,1,1,2,2,2,2,1,1,1,1,1,1,1,1,1,1,2,2,2,2,1,2,1,2,1,1,2,1,1,2,1,2,3,3,3,3,3,3,3,3])
private def rows : List Row := [
  .r12_2,  .r12_2,  .r12_2,  .r12_2,  .r12_1,  .r12_1,  .r12_1,  .r12_1,
  .r12_1,  .r12_1,  .r12_2,  .r12_1,  .r12_1,  .r12_1,  .r12_1,  .r12_1,
  .r12_1,  .r12_1,  .r12_1,  .r12_1,  .r12_1,  .r12_1,  .r12_2,  .r12_2,
  .r12_3,  .r12_0,  .r13_3,  .r14_3,  .r15_3,  .r16_2,  .r16_2,  .r16_1,
  .r16_1,  .r16_1,  .r16_1,  .r16_1,  .r16_1,  .r16_1,  .r16_1,  .r16_1,
  .r16_1,  .r16_1,  .r16_2,  .r16_1,  .r16_1,  .r16_1,  .r16_1,  .r16_1,
  .r16_1,  .r16_2,  .r16_2,  .r16_2,  .r16_2,  .r16_1,  .r16_1,  .r16_1,
  .r16_1,  .r16_1,  .r16_1,  .r16_1,  .r16_1,  .r16_1,  .r16_1,  .r16_2,
  .r16_2,  .r16_2,  .r16_2,  .r16_1,  .r16_2,  .r16_1,  .r16_2,  .r16_1,
  .r16_1,  .r16_2,  .r16_1,  .r16_1,  .r16_2,  .r16_1,  .r16_2,  .r16_3,
  .r17_3,  .r18_3,  .r19_3,  .r21_3,  .r21_3,  .r21_3,  .r21_2,  .r21_1,
  .r21_2,  .r21_1,  .r21_1,  .r21_2,  .r21_1,  .r21_1,  .r21_2,  .r21_1,
  .r21_2,  .r21_1,  .r21_2,  .r21_2,  .r21_2,  .r21_2,  .r21_1,  .r21_1,
  .r21_1,  .r21_1,  .r21_1,  .r21_1,  .r21_1,  .r21_1,  .r21_1,  .r21_1,
  .r21_2,  .r21_2,  .r21_2,  .r21_2,  .r21_1,  .r21_1,  .r21_1,  .r21_1,
  .r21_1,  .r21_1,  .r21_2,  .r21_1,  .r21_1,  .r21_1,  .r21_1,  .r21_1,
  .r21_1,  .r21_1,  .r21_1,  .r21_1,  .r21_1,  .r21_1,  .r21_2,  .r21_2,
  .r21_3,  .r21_0,  .r23_3,  .r28_3,  .r30_3,  .r32_3,  .r33_2,  .r34_2,
  .r36_2,  .r39_2,  .r47_2,  .r36_2,  .r39_1,  .r46_2,  .r36_1,  .r39_1,
  .r46_1,  .r36_1,  .r39_1,  .r46_1,  .r36_1,  .r39_1,  .r46_1,  .r36_1
]
private theorem computation : check snap96 (rows.map Row.move) = some snap256 := by
  decide +kernel
theorem block96to256 :
    IndexedAdvances checkingTarget.program 160 snap96.state snap96.window snap256.state snap256.window := by
  exact checked _ _ _ (fun m hm => by
    obtain ⟨r,_,rfl⟩ := List.mem_map.mp hm
    exact r.valid) computation
#print axioms block96to256
end Roadmap45.CheckerPrefix
