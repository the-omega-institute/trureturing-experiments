import SCopyK2Points
import SCopyEdge80
import SCopyEdge81
import SCopyEdge82
import SCopyEdge83
import SCopyEdge84
import SCopyEdge85
import SCopyEdge86
import SCopyEdge87
import SCopyEdge88
import SCopyEdge89
import SCopyEdge90
import SCopyEdge91
import SCopyEdge92
import SCopyEdge93
import SCopyEdge94
import SCopyEdge95

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)

private theorem path80 : CheckedPath checker 2048 checkp163840 p165888 :=
  checkedStages checker pages rows [11] _ _ edge80
private theorem path81 : CheckedPath checker 2048 p165888 p167936 :=
  checkedStages checker pages rows [11] _ _ edge81
private theorem path82 : CheckedPath checker 2048 p167936 p169984 :=
  checkedStages checker pages rows [11] _ _ edge82
private theorem path83 : CheckedPath checker 2048 p169984 p172032 :=
  checkedStages checker pages rows [11] _ _ edge83
private theorem path84 : CheckedPath checker 2048 p172032 p174080 :=
  checkedStages checker pages rows [11] _ _ edge84
private theorem path85 : CheckedPath checker 2048 p174080 p176128 :=
  checkedStages checker pages rows [11] _ _ edge85
private theorem path86 : CheckedPath checker 2048 p176128 p178176 :=
  checkedStages checker pages rows [11] _ _ edge86
private theorem path87 : CheckedPath checker 2048 p178176 p180224 :=
  checkedStages checker pages rows [11] _ _ edge87
private theorem path88 : CheckedPath checker 2048 p180224 p182272 :=
  checkedStages checker pages rows [11] _ _ edge88
private theorem path89 : CheckedPath checker 2048 p182272 p184320 :=
  checkedStages checker pages rows [11] _ _ edge89
private theorem path90 : CheckedPath checker 2048 p184320 p186368 :=
  checkedStages checker pages rows [11] _ _ edge90
private theorem path91 : CheckedPath checker 2048 p186368 p188416 :=
  checkedStages checker pages rows [11] _ _ edge91
private theorem path92 : CheckedPath checker 2048 p188416 p190464 :=
  checkedStages checker pages rows [11] _ _ edge92
private theorem path93 : CheckedPath checker 2048 p190464 p192512 :=
  checkedStages checker pages rows [11] _ _ edge93
private theorem path94 : CheckedPath checker 2048 p192512 p194560 :=
  checkedStages checker pages rows [11] _ _ edge94
private theorem path95 : CheckedPath checker 2048 p194560 checkp196608 :=
  checkedStages checker pages rows [11] _ _ edge95

theorem span5 : CheckedPath checker 32768 checkp163840 checkp196608 := by
  have joined80 := path80
  have joined81 := CheckedPath.join joined80 path81
  have joined82 := CheckedPath.join joined81 path82
  have joined83 := CheckedPath.join joined82 path83
  have joined84 := CheckedPath.join joined83 path84
  have joined85 := CheckedPath.join joined84 path85
  have joined86 := CheckedPath.join joined85 path86
  have joined87 := CheckedPath.join joined86 path87
  have joined88 := CheckedPath.join joined87 path88
  have joined89 := CheckedPath.join joined88 path89
  have joined90 := CheckedPath.join joined89 path90
  have joined91 := CheckedPath.join joined90 path91
  have joined92 := CheckedPath.join joined91 path92
  have joined93 := CheckedPath.join joined92 path93
  have joined94 := CheckedPath.join joined93 path94
  have joined95 := CheckedPath.join joined94 path95
  exact joined95

end Roadmap45.R4SCopy.K2Long
