import SCopyK2Points
import SCopyEdge96
import SCopyEdge97
import SCopyEdge98
import SCopyEdge99
import SCopyEdge100
import SCopyEdge101
import SCopyEdge102
import SCopyEdge103
import SCopyEdge104
import SCopyEdge105
import SCopyEdge106
import SCopyEdge107
import SCopyEdge108
import SCopyEdge109
import SCopyEdge110
import SCopyEdge111

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)

private theorem path96 : CheckedPath checker 2048 checkp196608 p198656 :=
  checkedStages checker pages rows [11] _ _ edge96
private theorem path97 : CheckedPath checker 2048 p198656 p200704 :=
  checkedStages checker pages rows [11] _ _ edge97
private theorem path98 : CheckedPath checker 2048 p200704 p202752 :=
  checkedStages checker pages rows [11] _ _ edge98
private theorem path99 : CheckedPath checker 2048 p202752 p204800 :=
  checkedStages checker pages rows [11] _ _ edge99
private theorem path100 : CheckedPath checker 2048 p204800 p206848 :=
  checkedStages checker pages rows [11] _ _ edge100
private theorem path101 : CheckedPath checker 2048 p206848 p208896 :=
  checkedStages checker pages rows [11] _ _ edge101
private theorem path102 : CheckedPath checker 2048 p208896 p210944 :=
  checkedStages checker pages rows [11] _ _ edge102
private theorem path103 : CheckedPath checker 2048 p210944 p212992 :=
  checkedStages checker pages rows [11] _ _ edge103
private theorem path104 : CheckedPath checker 2048 p212992 p215040 :=
  checkedStages checker pages rows [11] _ _ edge104
private theorem path105 : CheckedPath checker 2048 p215040 p217088 :=
  checkedStages checker pages rows [11] _ _ edge105
private theorem path106 : CheckedPath checker 2048 p217088 p219136 :=
  checkedStages checker pages rows [11] _ _ edge106
private theorem path107 : CheckedPath checker 2048 p219136 p221184 :=
  checkedStages checker pages rows [11] _ _ edge107
private theorem path108 : CheckedPath checker 2048 p221184 p223232 :=
  checkedStages checker pages rows [11] _ _ edge108
private theorem path109 : CheckedPath checker 2048 p223232 p225280 :=
  checkedStages checker pages rows [11] _ _ edge109
private theorem path110 : CheckedPath checker 2048 p225280 p227328 :=
  checkedStages checker pages rows [11] _ _ edge110
private theorem path111 : CheckedPath checker 2048 p227328 checkp229376 :=
  checkedStages checker pages rows [11] _ _ edge111

theorem span6 : CheckedPath checker 32768 checkp196608 checkp229376 := by
  have joined96 := path96
  have joined97 := CheckedPath.join joined96 path97
  have joined98 := CheckedPath.join joined97 path98
  have joined99 := CheckedPath.join joined98 path99
  have joined100 := CheckedPath.join joined99 path100
  have joined101 := CheckedPath.join joined100 path101
  have joined102 := CheckedPath.join joined101 path102
  have joined103 := CheckedPath.join joined102 path103
  have joined104 := CheckedPath.join joined103 path104
  have joined105 := CheckedPath.join joined104 path105
  have joined106 := CheckedPath.join joined105 path106
  have joined107 := CheckedPath.join joined106 path107
  have joined108 := CheckedPath.join joined107 path108
  have joined109 := CheckedPath.join joined108 path109
  have joined110 := CheckedPath.join joined109 path110
  have joined111 := CheckedPath.join joined110 path111
  exact joined111

end Roadmap45.R4SCopy.K2Long
