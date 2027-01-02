import SCopyK2Points
import SCopyEdge16
import SCopyEdge17Renamed
import SCopyEdge18
import SCopyEdge19Renamed
import SCopyEdge20
import SCopyEdge21Renamed
import SCopyEdge22
import SCopyEdge23Renamed
import SCopyEdge24
import SCopyEdge25Renamed
import SCopyEdge26
import SCopyEdge27Renamed
import SCopyEdge28
import SCopyEdge29Renamed
import SCopyEdge30
import SCopyEdge31Renamed

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)

private theorem path16 : CheckedPath checker 2048 checkp32768 p34816 :=
  checkedStages checker pages rows [11] _ _ edge16
private theorem path17 : CheckedPath checker 2048 p34816 p36864 :=
  checkedStages checker pages rows [11] _ _ edge17
private theorem path18 : CheckedPath checker 2048 p36864 p38912 :=
  checkedStages checker pages rows [11] _ _ edge18
private theorem path19 : CheckedPath checker 2048 p38912 p40960 :=
  checkedStages checker pages rows [11] _ _ edge19
private theorem path20 : CheckedPath checker 2048 p40960 p43008 :=
  checkedStages checker pages rows [11] _ _ edge20
private theorem path21 : CheckedPath checker 2048 p43008 p45056 :=
  checkedStages checker pages rows [11] _ _ edge21
private theorem path22 : CheckedPath checker 2048 p45056 p47104 :=
  checkedStages checker pages rows [11] _ _ edge22
private theorem path23 : CheckedPath checker 2048 p47104 p49152 :=
  checkedStages checker pages rows [11] _ _ edge23
private theorem path24 : CheckedPath checker 2048 p49152 p51200 :=
  checkedStages checker pages rows [11] _ _ edge24
private theorem path25 : CheckedPath checker 2048 p51200 p53248 :=
  checkedStages checker pages rows [11] _ _ edge25
private theorem path26 : CheckedPath checker 2048 p53248 p55296 :=
  checkedStages checker pages rows [11] _ _ edge26
private theorem path27 : CheckedPath checker 2048 p55296 p57344 :=
  checkedStages checker pages rows [11] _ _ edge27
private theorem path28 : CheckedPath checker 2048 p57344 p59392 :=
  checkedStages checker pages rows [11] _ _ edge28
private theorem path29 : CheckedPath checker 2048 p59392 p61440 :=
  checkedStages checker pages rows [11] _ _ edge29
private theorem path30 : CheckedPath checker 2048 p61440 p63488 :=
  checkedStages checker pages rows [11] _ _ edge30
private theorem path31 : CheckedPath checker 2048 p63488 checkp65536 :=
  checkedStages checker pages rows [11] _ _ edge31

theorem span1 : CheckedPath checker 32768 checkp32768 checkp65536 := by
  have joined16 := path16
  have joined17 := CheckedPath.join joined16 path17
  have joined18 := CheckedPath.join joined17 path18
  have joined19 := CheckedPath.join joined18 path19
  have joined20 := CheckedPath.join joined19 path20
  have joined21 := CheckedPath.join joined20 path21
  have joined22 := CheckedPath.join joined21 path22
  have joined23 := CheckedPath.join joined22 path23
  have joined24 := CheckedPath.join joined23 path24
  have joined25 := CheckedPath.join joined24 path25
  have joined26 := CheckedPath.join joined25 path26
  have joined27 := CheckedPath.join joined26 path27
  have joined28 := CheckedPath.join joined27 path28
  have joined29 := CheckedPath.join joined28 path29
  have joined30 := CheckedPath.join joined29 path30
  have joined31 := CheckedPath.join joined30 path31
  exact joined31

end Roadmap45.R4SCopy.K2Long
