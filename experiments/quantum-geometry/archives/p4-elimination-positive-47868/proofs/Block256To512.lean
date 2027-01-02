import ContinuationKernel
import ReusedPrefixROM
import Rows256To512

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Rewriting.TypedSKExecutableAcceptance (normalizingTarget)
open Roadmap45.IndexedWindow.L2 (LiveTrace)

def at256 : Snapshot := (90, 136, [1, 1, 1, 1, 1, 1, 1, 3, 0], [1, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 1, 2, 1, 2, 1, 1, 2, 1, 1, 2, 1, 2, 3, 3, 3, 3, 3, 0, 0])
def at512 : Snapshot := (184, 147, [2, 1, 1, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 3, 0], [2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 1, 2, 1, 2, 1, 1, 2, 1, 1, 2, 1, 2, 3, 3, 3, 3, 3, 0, 0, 0])

private def route : List CertifiedMove := [
  firstrow90_1, firstrow64_1, firstrow72_1, firstrow90_1, firstrow64_1, firstrow72_1, firstrow90_1, firstrow64_1, firstrow72_1, firstrow90_1
  , firstrow64_1, row72_2, row91_1, firstrow64_2, firstrow72_1, firstrow90_2, firstrow64_1, firstrow72_1, firstrow90_1, firstrow64_1
  , firstrow72_1, firstrow90_1, firstrow64_1, firstrow72_1, firstrow90_1, firstrow64_1, firstrow72_1, firstrow90_1, firstrow64_1, firstrow72_1
  , firstrow90_1, firstrow64_1, row72_2, row91_1, firstrow64_2, row72_2, row91_2, firstrow64_2, row72_2, row91_2
  , firstrow64_2, row72_2, row91_2, firstrow64_2, firstrow72_1, firstrow90_2, firstrow64_1, firstrow72_1, firstrow90_1, firstrow64_1
  , firstrow72_1, firstrow90_1, firstrow64_1, firstrow72_1, firstrow90_1, firstrow64_1, firstrow72_1, firstrow90_1, firstrow64_1, firstrow72_1
  , firstrow90_1, firstrow64_1, firstrow72_1, firstrow90_1, firstrow64_1, firstrow72_1, firstrow90_1, firstrow64_1, firstrow72_1, firstrow90_1
  , firstrow64_1, firstrow72_1, firstrow90_1, firstrow64_1, row72_2, row91_1, firstrow64_2, row72_2, row91_2, firstrow64_2
  , row72_2, row91_2, firstrow64_2, row72_2, row91_2, firstrow64_2, firstrow72_1, firstrow90_2, firstrow64_1, row72_2
  , row91_1, firstrow64_2, firstrow72_1, firstrow90_2, firstrow64_1, row72_2, row91_1, firstrow64_2, firstrow72_1, firstrow90_2
  , firstrow64_1, firstrow72_1, firstrow90_1, firstrow64_1, row72_2, row91_1, firstrow64_2, firstrow72_1, firstrow90_2, firstrow64_1
  , firstrow72_1, firstrow90_1, firstrow64_1, row72_2, row91_1, firstrow64_2, firstrow72_1, firstrow90_2, firstrow64_1, row72_2
  , row91_1, firstrow64_2, row72_3, row92_2, row64_3, row72_3, row92_3, row64_3, row72_3, row92_3
  , row64_3, row72_3, row92_3, row64_3, row72_3, row92_3, row64_3, row72_0, row89_3, row100_0
  , row107_0, row114_3, row121_3, row121_3, row121_3, row121_3, row121_3, row121_2, row121_1, row121_2
  , row121_1, row121_1, row121_2, row121_1, row121_1, row121_2, row121_1, row121_2, row121_1, row121_2
  , row121_2, row121_2, row121_2, row121_1, row121_1, row121_1, row121_1, row121_1, row121_1, row121_1
  , row121_1, row121_1, row121_1, row121_2, row121_2, row121_2, row121_2, row121_1, row121_1, row121_1
  , row121_1, row121_1, row121_1, row121_2, row121_1, row121_1, row121_1, row121_1, row121_1, row121_1
  , row121_1, row121_1, row121_1, row121_1, row121_1, row121_3, row121_0, row130_3, row139_3, row154_3
  , row163_1, row172_1, row184_1, row197_1, row228_1, row184_1, row197_1, row228_1, row184_1, row197_1
  , row228_1, row184_1, row197_1, row228_1, row184_1, row197_1, row228_1, row184_1, row197_1, row228_1
  , row184_1, row197_1, row228_1, row184_1, row197_1, row228_1, row184_1, row197_1, row228_1, row184_1
  , row197_1, row228_1, row184_1, row197_2, row229_1, row184_2, row197_1, row228_2, row184_1, row197_1
  , row228_1, row184_1, row197_1, row228_1, row184_1, row197_1, row228_1, row184_1, row197_1, row228_1
  , row184_1, row197_1, row228_1, row184_1, row197_2, row229_1
]

private theorem computation : check at256 route = some at512 := by
  decide +kernel

theorem block256To512 :
    LiveTrace normalizingTarget.program 256
      at256.source.state at256.source.window at512.source.state at512.source.window :=
  checked _ _ _ computation

#print axioms block256To512
end Roadmap45.NormalFullContinuation
