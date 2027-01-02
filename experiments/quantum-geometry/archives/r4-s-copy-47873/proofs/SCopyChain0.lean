import SCopyK2Points
import SCopyEdge0
import SCopyEdge1Renamed
import SCopyEdge2
import SCopyEdge3Renamed
import SCopyEdge4
import SCopyEdge5Renamed
import SCopyEdge6
import SCopyEdge7Renamed
import SCopyEdge8
import SCopyEdge9Renamed
import SCopyEdge10
import SCopyEdge11Renamed
import SCopyEdge12
import SCopyEdge13Renamed
import SCopyEdge14
import SCopyEdge15Renamed

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)

private theorem path0 : CheckedPath checker 2048 firstPosition p2048 :=
  checkedStages checker pages rows [11] _ _ edge0
private theorem path1 : CheckedPath checker 2048 p2048 p4096 :=
  checkedStages checker pages rows [11] _ _ edge1
private theorem path2 : CheckedPath checker 2048 p4096 p6144 :=
  checkedStages checker pages rows [11] _ _ edge2
private theorem path3 : CheckedPath checker 2048 p6144 p8192 :=
  checkedStages checker pages rows [11] _ _ edge3
private theorem path4 : CheckedPath checker 2048 p8192 p10240 :=
  checkedStages checker pages rows [11] _ _ edge4
private theorem path5 : CheckedPath checker 2048 p10240 p12288 :=
  checkedStages checker pages rows [11] _ _ edge5
private theorem path6 : CheckedPath checker 2048 p12288 p14336 :=
  checkedStages checker pages rows [11] _ _ edge6
private theorem path7 : CheckedPath checker 2048 p14336 p16384 :=
  checkedStages checker pages rows [11] _ _ edge7
private theorem path8 : CheckedPath checker 2048 p16384 p18432 :=
  checkedStages checker pages rows [11] _ _ edge8
private theorem path9 : CheckedPath checker 2048 p18432 p20480 :=
  checkedStages checker pages rows [11] _ _ edge9
private theorem path10 : CheckedPath checker 2048 p20480 p22528 :=
  checkedStages checker pages rows [11] _ _ edge10
private theorem path11 : CheckedPath checker 2048 p22528 p24576 :=
  checkedStages checker pages rows [11] _ _ edge11
private theorem path12 : CheckedPath checker 2048 p24576 p26624 :=
  checkedStages checker pages rows [11] _ _ edge12
private theorem path13 : CheckedPath checker 2048 p26624 p28672 :=
  checkedStages checker pages rows [11] _ _ edge13
private theorem path14 : CheckedPath checker 2048 p28672 p30720 :=
  checkedStages checker pages rows [11] _ _ edge14
private theorem path15 : CheckedPath checker 2048 p30720 checkp32768 :=
  checkedStages checker pages rows [11] _ _ edge15

theorem span0 : CheckedPath checker 32768 firstPosition checkp32768 := by
  have joined0 := path0
  have joined1 := CheckedPath.join joined0 path1
  have joined2 := CheckedPath.join joined1 path2
  have joined3 := CheckedPath.join joined2 path3
  have joined4 := CheckedPath.join joined3 path4
  have joined5 := CheckedPath.join joined4 path5
  have joined6 := CheckedPath.join joined5 path6
  have joined7 := CheckedPath.join joined6 path7
  have joined8 := CheckedPath.join joined7 path8
  have joined9 := CheckedPath.join joined8 path9
  have joined10 := CheckedPath.join joined9 path10
  have joined11 := CheckedPath.join joined10 path11
  have joined12 := CheckedPath.join joined11 path12
  have joined13 := CheckedPath.join joined12 path13
  have joined14 := CheckedPath.join joined13 path14
  have joined15 := CheckedPath.join joined14 path15
  exact joined15

end Roadmap45.R4SCopy.K2Long
