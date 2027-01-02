import SCopyK2Points
import SCopyEdge128
import SCopyEdge129
import SCopyEdge130
import SCopyEdge131
import SCopyEdge132
import SCopyEdge133
import SCopyEdge134
import SCopyEdge135
import SCopyEdge136
import SCopyEdge137
import SCopyEdge138
import SCopyEdge139
import SCopyEdge140
import SCopyEdge141
import SCopyEdge142
import SCopyEdge143

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)

private theorem path128 : CheckedPath checker 2048 checkp262144 p264192 :=
  checkedStages checker pages rows [11] _ _ edge128
private theorem path129 : CheckedPath checker 2048 p264192 p266240 :=
  checkedStages checker pages rows [11] _ _ edge129
private theorem path130 : CheckedPath checker 2048 p266240 p268288 :=
  checkedStages checker pages rows [11] _ _ edge130
private theorem path131 : CheckedPath checker 2048 p268288 p270336 :=
  checkedStages checker pages rows [11] _ _ edge131
private theorem path132 : CheckedPath checker 2048 p270336 p272384 :=
  checkedStages checker pages rows [11] _ _ edge132
private theorem path133 : CheckedPath checker 2048 p272384 p274432 :=
  checkedStages checker pages rows [11] _ _ edge133
private theorem path134 : CheckedPath checker 2048 p274432 p276480 :=
  checkedStages checker pages rows [11] _ _ edge134
private theorem path135 : CheckedPath checker 2048 p276480 p278528 :=
  checkedStages checker pages rows [11] _ _ edge135
private theorem path136 : CheckedPath checker 2048 p278528 p280576 :=
  checkedStages checker pages rows [11] _ _ edge136
private theorem path137 : CheckedPath checker 2048 p280576 p282624 :=
  checkedStages checker pages rows [11] _ _ edge137
private theorem path138 : CheckedPath checker 2048 p282624 p284672 :=
  checkedStages checker pages rows [11] _ _ edge138
private theorem path139 : CheckedPath checker 2048 p284672 p286720 :=
  checkedStages checker pages rows [11] _ _ edge139
private theorem path140 : CheckedPath checker 2048 p286720 p288768 :=
  checkedStages checker pages rows [11] _ _ edge140
private theorem path141 : CheckedPath checker 2048 p288768 p290816 :=
  checkedStages checker pages rows [11] _ _ edge141
private theorem path142 : CheckedPath checker 2048 p290816 p292864 :=
  checkedStages checker pages rows [11] _ _ edge142
private theorem path143 : CheckedPath checker 2048 p292864 checkp294912 :=
  checkedStages checker pages rows [11] _ _ edge143

theorem span8 : CheckedPath checker 32768 checkp262144 checkp294912 := by
  have joined128 := path128
  have joined129 := CheckedPath.join joined128 path129
  have joined130 := CheckedPath.join joined129 path130
  have joined131 := CheckedPath.join joined130 path131
  have joined132 := CheckedPath.join joined131 path132
  have joined133 := CheckedPath.join joined132 path133
  have joined134 := CheckedPath.join joined133 path134
  have joined135 := CheckedPath.join joined134 path135
  have joined136 := CheckedPath.join joined135 path136
  have joined137 := CheckedPath.join joined136 path137
  have joined138 := CheckedPath.join joined137 path138
  have joined139 := CheckedPath.join joined138 path139
  have joined140 := CheckedPath.join joined139 path140
  have joined141 := CheckedPath.join joined140 path141
  have joined142 := CheckedPath.join joined141 path142
  have joined143 := CheckedPath.join joined142 path143
  exact joined143

end Roadmap45.R4SCopy.K2Long
