import SCopyK2Points
import SCopyEdge112
import SCopyEdge113
import SCopyEdge114
import SCopyEdge115
import SCopyEdge116
import SCopyEdge117
import SCopyEdge118
import SCopyEdge119
import SCopyEdge120
import SCopyEdge121
import SCopyEdge122
import SCopyEdge123
import SCopyEdge124
import SCopyEdge125
import SCopyEdge126
import SCopyEdge127

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)

private theorem path112 : CheckedPath checker 2048 checkp229376 p231424 :=
  checkedStages checker pages rows [11] _ _ edge112
private theorem path113 : CheckedPath checker 2048 p231424 p233472 :=
  checkedStages checker pages rows [11] _ _ edge113
private theorem path114 : CheckedPath checker 2048 p233472 p235520 :=
  checkedStages checker pages rows [11] _ _ edge114
private theorem path115 : CheckedPath checker 2048 p235520 p237568 :=
  checkedStages checker pages rows [11] _ _ edge115
private theorem path116 : CheckedPath checker 2048 p237568 p239616 :=
  checkedStages checker pages rows [11] _ _ edge116
private theorem path117 : CheckedPath checker 2048 p239616 p241664 :=
  checkedStages checker pages rows [11] _ _ edge117
private theorem path118 : CheckedPath checker 2048 p241664 p243712 :=
  checkedStages checker pages rows [11] _ _ edge118
private theorem path119 : CheckedPath checker 2048 p243712 p245760 :=
  checkedStages checker pages rows [11] _ _ edge119
private theorem path120 : CheckedPath checker 2048 p245760 p247808 :=
  checkedStages checker pages rows [11] _ _ edge120
private theorem path121 : CheckedPath checker 2048 p247808 p249856 :=
  checkedStages checker pages rows [11] _ _ edge121
private theorem path122 : CheckedPath checker 2048 p249856 p251904 :=
  checkedStages checker pages rows [11] _ _ edge122
private theorem path123 : CheckedPath checker 2048 p251904 p253952 :=
  checkedStages checker pages rows [11] _ _ edge123
private theorem path124 : CheckedPath checker 2048 p253952 p256000 :=
  checkedStages checker pages rows [11] _ _ edge124
private theorem path125 : CheckedPath checker 2048 p256000 p258048 :=
  checkedStages checker pages rows [11] _ _ edge125
private theorem path126 : CheckedPath checker 2048 p258048 p260096 :=
  checkedStages checker pages rows [11] _ _ edge126
private theorem path127 : CheckedPath checker 2048 p260096 checkp262144 :=
  checkedStages checker pages rows [11] _ _ edge127

theorem span7 : CheckedPath checker 32768 checkp229376 checkp262144 := by
  have joined112 := path112
  have joined113 := CheckedPath.join joined112 path113
  have joined114 := CheckedPath.join joined113 path114
  have joined115 := CheckedPath.join joined114 path115
  have joined116 := CheckedPath.join joined115 path116
  have joined117 := CheckedPath.join joined116 path117
  have joined118 := CheckedPath.join joined117 path118
  have joined119 := CheckedPath.join joined118 path119
  have joined120 := CheckedPath.join joined119 path120
  have joined121 := CheckedPath.join joined120 path121
  have joined122 := CheckedPath.join joined121 path122
  have joined123 := CheckedPath.join joined122 path123
  have joined124 := CheckedPath.join joined123 path124
  have joined125 := CheckedPath.join joined124 path125
  have joined126 := CheckedPath.join joined125 path126
  have joined127 := CheckedPath.join joined126 path127
  exact joined127

end Roadmap45.R4SCopy.K2Long
