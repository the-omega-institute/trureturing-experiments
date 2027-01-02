import ContinuationKernel
import Rows256To512
import Rows512To1536
import ReusedPrefixROM

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Rewriting.TypedSKExecutableAcceptance (normalizingTarget)
open Roadmap45.IndexedWindow.L2 (LiveTrace)

def from512 : Snapshot := (184, 147, [2, 1, 1, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 3, 0], [2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 1, 2, 1, 2, 1, 1, 2, 1, 1, 2, 1, 2, 3, 3, 3, 3, 3, 0, 0, 0])
def until1536 : Snapshot := (191, 149, [1, 1, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 1, 3, 0], [1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 1, 2, 1, 2, 1, 1, 2, 1, 1, 2, 1, 2, 3, 2, 2, 1, 3, 3, 3, 3, 0, 0, 0])

private def route : List CertifiedMove := [
  row184_2, row197_2, row229_2, row184_2, row197_2, row229_2, row184_2, row197_2, row229_2, row184_2
  , row197_1, row228_2, row184_1, row197_1, row228_1, row184_1, row197_1, row228_1, row184_1, row197_1
  , row228_1, row184_1, row197_1, row228_1, row184_1, row197_1, row228_1, row184_1, row197_1, row228_1
  , row184_1, row197_1, row228_1, row184_1, row197_1, row228_1, row184_1, row197_1, row228_1, row184_1
  , row197_2, row229_1, row184_2, row197_2, row229_2, row184_2, row197_2, row229_2, row184_2, row197_2
  , row229_2, row184_2, row197_1, row228_2, row184_1, row197_2, row229_1, row184_2, row197_1, row228_2
  , row184_1, row197_2, row229_1, row184_2, row197_1, row228_2, row184_1, row197_1, row228_1, row184_1
  , row197_2, row229_1, row184_2, row197_1, row228_2, row184_1, row197_1, row228_1, row184_1, row197_2
  , row229_1, row184_2, row197_1, row228_2, row184_1, row197_2, row229_1, row184_2, row197_3, row230_2
  , row184_3, row197_3, row230_3, row184_3, row197_3, row230_3, row184_3, row197_3, row230_3, row184_3
  , row197_3, row230_3, row184_3, row197_0, row227_3, row245_0, row257_0, row275_3, row287_3, row287_3
  , row287_3, row287_3, row287_3, row287_2, row287_1, row287_2, row287_1, row287_1, row287_2, row287_1
  , row287_1, row287_2, row287_1, row287_2, row287_1, row287_2, row287_2, row287_2, row287_2, row287_1
  , row287_1, row287_1, row287_1, row287_1, row287_1, row287_1, row287_1, row287_1, row287_1, row287_2
  , row287_2, row287_2, row287_2, row287_1, row287_1, row287_1, row287_1, row287_1, row287_1, row287_2
  , row287_1, row287_1, row287_1, row287_1, row287_1, row287_1, row287_1, row287_1, row287_1, row287_1
  , row287_3, row287_0, row299_3, row309_3, row319_3, row329_1, row329_1, row329_1, row329_1, row329_1
  , row329_1, row329_1, row329_1, row329_1, row329_1, row329_2, row329_1, row329_1, row329_1, row329_1
  , row329_1, row329_1, row329_2, row329_2, row329_2, row329_2, row329_1, row329_1, row329_1, row329_1
  , row329_1, row329_1, row329_1, row329_1, row329_1, row329_1, row329_2, row329_2, row329_2, row329_2
  , row329_1, row329_2, row329_1, row329_2, row329_1, row329_1, row329_2, row329_1, row329_1, row329_2
  , row329_1, row329_2, row329_3, row339_3, row349_3, row372_3, row372_3, row372_3, row372_0, row371_3
  , row381_3, row381_3, row381_3, row381_3, row381_1, row381_3, row381_2, row381_1, row381_2, row381_1
  , row381_1, row381_2, row381_1, row381_1, row381_2, row381_1, row381_2, row381_1, row381_2, row381_2
  , row381_2, row381_2, row381_1, row381_1, row381_1, row381_1, row381_1, row381_1, row381_1, row381_1
  , row381_1, row381_1, row381_2, row381_2, row381_2, row381_2, row381_1, row381_1, row381_1, row381_1
  , row381_1, row381_1, row381_2, row381_1, row381_1, row381_1, row381_1, row381_1, row381_1, row381_1
  , row381_1, row381_1, row381_1, row381_3, row381_0, row390_3, row399_3, row408_3, row417_1, row417_1
  , row417_1, row417_1, row417_1, row417_1, row417_1, row417_1, row417_1, row417_1, row417_2, row417_1
  , row417_1, row417_1, row417_1, row417_1, row417_1, row417_2, row417_2, row417_2, row417_2, row417_1
  , row417_1, row417_1, row417_1, row417_1, row417_1, row417_1, row417_1, row417_1, row417_1, row417_2
  , row417_2, row417_2, row417_2, row417_1, row417_2, row417_1, row417_2, row417_1, row417_1, row417_2
  , row417_1, row417_1, row417_2, row417_1, row417_2, row417_3, row426_1, row437_1, row457_3, row458_3
  , row458_3, row458_3, row458_0, row456_3, row481_3, row481_3, row481_3, row481_3, row481_1, row481_2
  , row481_3, row481_2, row481_1, row481_2, row481_1, row481_1, row481_2, row481_1, row481_1, row481_2
  , row481_1, row481_2, row481_1, row481_2, row481_2, row481_2, row481_2, row481_1, row481_1, row481_1
  , row481_1, row481_1, row481_1, row481_1, row481_1, row481_1, row481_1, row481_2, row481_2, row481_2
  , row481_2, row481_1, row481_1, row481_1, row481_1, row481_1, row481_1, row481_2, row481_1, row481_1
  , row481_1, row481_1, row481_1, row481_1, row481_1, row481_1, row481_1, row481_1, row481_3, row481_0
  , row492_3, row503_3, row514_3, row527_1, row527_1, row527_1, row527_1, row527_1, row527_1, row527_1
  , row527_1, row527_1, row527_1, row527_2, row527_1, row527_1, row527_1, row527_1, row527_1, row527_1
  , row527_2, row527_2, row527_2, row527_2, row527_1, row527_1, row527_1, row527_1, row527_1, row527_1
  , row527_1, row527_1, row527_1, row527_1, row527_2, row527_2, row527_2, row527_2, row527_1, row527_2
  , row527_1, row527_2, row527_1, row527_1, row527_2, row527_1, row527_1, row527_2, row527_1, row527_2
  , row527_3, row540_2, row562_2, row562_1, row556_3, row570_3, row570_3, row570_3, row570_0, row569_3
  , row588_3, row588_3, row588_3, row588_3, row588_1, row588_2, row588_2, row588_3, row588_2, row588_1
  , row588_2, row588_1, row588_1, row588_2, row588_1, row588_1, row588_2, row588_1, row588_2, row588_1
  , row588_2, row588_2, row588_2, row588_2, row588_1, row588_1, row588_1, row588_1, row588_1, row588_1
  , row588_1, row588_1, row588_1, row588_1, row588_2, row588_2, row588_2, row588_2, row588_1, row588_1
  , row588_1, row588_1, row588_1, row588_1, row588_2, row588_1, row588_1, row588_1, row588_1, row588_1
  , row588_1, row588_1, row588_1, row588_1, row588_1, row588_3, row588_0, row600_3, firstrow0_3, firstrow1_3
  , row2_1, row3_1, row4_1, row7_1, row11_1, row4_1, row7_1, row11_1, row4_1, row7_1
  , row11_1, row4_1, row7_1, row11_1, row4_1, row7_1, row11_1, row4_1, row7_1, row11_1
  , row4_1, row7_1, row11_1, row4_1, row7_1, row11_1, row4_1, row7_1, row11_1, row4_1
  , row7_2, row12_1, row4_2, row7_1, row11_2, row4_1, row7_1, row11_1, row4_1, row7_1
  , row11_1, row4_1, row7_1, row11_1, row4_1, row7_1, row11_1, row4_1, row7_1, row11_1
  , row4_1, row7_2, row12_1, row4_2, row7_2, row12_2, row4_2, row7_2, row12_2, row4_2
  , row7_2, row12_2, row4_2, row7_1, row11_2, row4_1, row7_1, row11_1, row4_1, row7_1
  , row11_1, row4_1, row7_1, row11_1, row4_1, row7_1, row11_1, row4_1, row7_1, row11_1
  , row4_1, row7_1, row11_1, row4_1, row7_1, row11_1, row4_1, row7_1, row11_1, row4_1
  , row7_1, row11_1, row4_1, row7_2, row12_1, row4_2, row7_2, row12_2, row4_2, row7_2
  , row12_2, row4_2, row7_2, row12_2, row4_2, row7_1, row11_2, row4_1, row7_2, row12_1
  , row4_2, row7_1, row11_2, row4_1, row7_2, row12_1, row4_2, row7_1, row11_2, row4_1
  , row7_1, row11_1, row4_1, row7_2, row12_1, row4_2, row7_1, row11_2, row4_1, row7_1
  , row11_1, row4_1, row7_2, row12_1, row4_2, row7_1, row11_2, row4_1, row7_2, row12_1
  , row4_2, row7_3, row13_2, row4_3, row7_2, row12_3, row4_2, row7_2, row12_2, row4_2
  , row7_1, row11_2, row4_1, row7_3, row13_1, row4_3, row7_3, row13_3, row4_3, row7_3
  , row13_3, row4_3, row7_3, row13_3, row4_3, row7_0, row10_3, row19_0, row22_0, row25_3
  , row28_3, row28_3, row28_3, row28_3, row28_1, row28_2, row28_2, row28_3, row28_2, row28_1
  , row28_2, row28_1, row28_1, row28_2, row28_1, row28_1, row28_2, row28_1, row28_2, row28_1
  , row28_2, row28_2, row28_2, row28_2, row28_1, row28_1, row28_1, row28_1, row28_1, row28_1
  , row28_1, row28_1, row28_1, row28_1, row28_2, row28_2, row28_2, row28_2, row28_1, row28_1
  , row28_1, row28_1, row28_1, row28_1, row28_2, row28_1, row28_1, row28_1, row28_1, row28_1
  , row28_1, row28_1, row28_1, row28_1, row28_3, row28_0, row31_3, row34_3, row39_3, row44_1
  , row55_1, row60_1, row68_1, row77_1, row60_1, row68_1, row77_1, row60_1, row68_1, row77_1
  , row60_1, row68_1, row77_1, row60_1, row68_1, row77_1, row60_1, row68_1, row77_1, row60_1
  , row68_1, row77_1, row60_1, row68_1, row77_1, row60_1, row68_2, row78_1, row60_2, row68_1
  , row77_2, row60_1, row68_1, row77_1, row60_1, row68_1, row77_1, row60_1, row68_1, row77_1
  , row60_1, row68_1, row77_1, row60_1, row68_1, row77_1, row60_1, row68_2, row78_1, row60_2
  , row68_2, row78_2, row60_2, row68_2, row78_2, row60_2, row68_2, row78_2, row60_2, row68_1
  , row77_2, row60_1, row68_1, row77_1, row60_1, row68_1, row77_1, row60_1, row68_1, row77_1
  , row60_1, row68_1, row77_1, row60_1, row68_1, row77_1, row60_1, row68_1, row77_1, row60_1
  , row68_1, row77_1, row60_1, row68_1, row77_1, row60_1, row68_1, row77_1, row60_1, row68_2
  , row78_1, row60_2, row68_2, row78_2, row60_2, row68_2, row78_2, row60_2, row68_2, row78_2
  , row60_2, row68_1, row77_2, row60_1, row68_2, row78_1, row60_2, row68_1, row77_2, row60_1
  , row68_2, row78_1, row60_2, row68_1, row77_2, row60_1, row68_1, row77_1, row60_1, row68_2
  , row78_1, row60_2, row68_1, row77_2, row60_1, row68_1, row77_1, row60_1, row68_2, row78_1
  , row60_2, row68_1, row77_2, row60_1, row68_2, row78_1, row60_2, row68_3, row79_2, row60_3
  , row68_2, row78_3, row60_2, row68_2, row78_2, row60_2, row68_1, row77_2, row60_1, row68_3
  , row79_1, row60_3, row68_3, row79_3, row60_3, row68_3, row79_3, row60_3, row68_3, row79_3
  , row60_3, row68_0, row76_3, row96_0, row104_0, row111_3, row118_3, row118_3, row118_3, row118_3
  , row118_1, row118_2, row118_2, row118_3, row118_2, row118_1, row118_2, row118_1, row118_1, row118_2
  , row118_1, row118_1, row118_2, row118_1, row118_2, row118_1, row118_2, row118_2, row118_2, row118_2
  , row118_1, row118_1, row118_1, row118_1, row118_1, row118_1, row118_1, row118_1, row118_1, row118_1
  , row118_2, row118_2, row118_2, row118_2, row118_1, row118_1, row118_1, row118_1, row118_1, row118_1
  , row118_2, row118_1, row118_1, row118_1, row118_1, row118_1, row118_1, row118_1, row118_1, row118_3
  , row118_0, row127_3, row136_3, row151_3, row160_1, row169_1, row178_1, row191_1, row204_1, row178_1
  , row191_1, row204_1, row178_1, row191_1, row204_1, row178_1, row191_1, row204_1, row178_1, row191_1
  , row204_1, row178_1, row191_1, row204_1, row178_1, row191_1, row204_1, row178_1, row191_2, row205_1
  , row178_2, row191_1, row204_2, row178_1, row191_1, row204_1, row178_1, row191_1, row204_1, row178_1
  , row191_1, row204_1, row178_1, row191_1, row204_1, row178_1, row191_1, row204_1, row178_1, row191_2
  , row205_1, row178_2, row191_2, row205_2, row178_2, row191_2, row205_2, row178_2, row191_2, row205_2
  , row178_2, row191_1, row204_2, row178_1
]

private theorem computation : check from512 route = some until1536 := by
  decide +kernel

theorem block512To1536 :
    LiveTrace normalizingTarget.program 1024
      from512.source.state from512.source.window until1536.source.state until1536.source.window :=
  checked _ _ _ computation

#print axioms block512To1536
end Roadmap45.NormalFullContinuation
