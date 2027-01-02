import CheckerPrefixBlock0
set_option autoImplicit false
set_option maxRecDepth 4096
namespace Roadmap45.CheckerPrefix
open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSKExecutableAcceptance (checkingTarget)
open RandomAccessTape (IndexedAdvances)
def snap96 : Snapshot := (12,151,[2,2,2,1,1,1,1,1,1,2,1,1,1,1,1,1,1,1,1,1,1,2,2,3],[2,1,1,1,1,1,1,1,1,1,1,2,2,2,2,1,2,1,2,1,1,2,1,1,2,1,2,3,3,3,3,3,3,3,3])
private def rows : List Row := [
  .r2_1,  .r2_1,  .r2_1,  .r2_1,  .r2_2,  .r2_2,  .r2_2,  .r2_2,
  .r2_1,  .r2_2,  .r2_1,  .r2_2,  .r2_1,  .r2_1,  .r2_2,  .r2_1,
  .r2_1,  .r2_2,  .r2_1,  .r2_2,  .r2_0,  .r3_3,  .r4_0,  .r5_0,
  .r6_0,  .r7_0,  .r8_0,  .r9_0,  .r10_0,  .r11_3,  .r12_3,  .r12_3,
  .r12_3,  .r12_3,  .r12_3,  .r12_3,  .r12_3,  .r12_3,  .r12_2,  .r12_1,
  .r12_2,  .r12_1,  .r12_1,  .r12_2,  .r12_1,  .r12_1,  .r12_2,  .r12_1,
  .r12_2,  .r12_1,  .r12_2,  .r12_2,  .r12_2,  .r12_2,  .r12_1,  .r12_1,
  .r12_1,  .r12_1,  .r12_1,  .r12_1,  .r12_1,  .r12_1,  .r12_1,  .r12_1
]
private theorem computation : check snap32 (rows.map Row.move) = some snap96 := by
  decide +kernel
theorem block32to96 :
    IndexedAdvances checkingTarget.program 64 snap32.state snap32.window snap96.state snap96.window := by
  exact checked _ _ _ (fun m hm => by
    obtain ⟨r,_,rfl⟩ := List.mem_map.mp hm
    exact r.valid) computation
#print axioms block32to96
end Roadmap45.CheckerPrefix
