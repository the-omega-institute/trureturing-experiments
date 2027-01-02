import SCopyK2Points
import SCopyEdge32
import SCopyEdge33Renamed
import SCopyEdge34
import SCopyEdge35Renamed
import SCopyEdge36
import SCopyEdge37Renamed
import SCopyEdge38
import SCopyEdge39Renamed
import SCopyEdge40
import SCopyEdge41Renamed
import SCopyEdge42
import SCopyEdge43Renamed
import SCopyEdge44
import SCopyEdge45Renamed
import SCopyEdge46
import SCopyEdge47Renamed

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)

private theorem path32 : CheckedPath checker 2048 checkp65536 p67584 :=
  checkedStages checker pages rows [11] _ _ edge32
private theorem path33 : CheckedPath checker 2048 p67584 p69632 :=
  checkedStages checker pages rows [11] _ _ edge33
private theorem path34 : CheckedPath checker 2048 p69632 p71680 :=
  checkedStages checker pages rows [11] _ _ edge34
private theorem path35 : CheckedPath checker 2048 p71680 p73728 :=
  checkedStages checker pages rows [11] _ _ edge35
private theorem path36 : CheckedPath checker 2048 p73728 p75776 :=
  checkedStages checker pages rows [11] _ _ edge36
private theorem path37 : CheckedPath checker 2048 p75776 p77824 :=
  checkedStages checker pages rows [11] _ _ edge37
private theorem path38 : CheckedPath checker 2048 p77824 p79872 :=
  checkedStages checker pages rows [11] _ _ edge38
private theorem path39 : CheckedPath checker 2048 p79872 p81920 :=
  checkedStages checker pages rows [11] _ _ edge39
private theorem path40 : CheckedPath checker 2048 p81920 p83968 :=
  checkedStages checker pages rows [11] _ _ edge40
private theorem path41 : CheckedPath checker 2048 p83968 p86016 :=
  checkedStages checker pages rows [11] _ _ edge41
private theorem path42 : CheckedPath checker 2048 p86016 p88064 :=
  checkedStages checker pages rows [11] _ _ edge42
private theorem path43 : CheckedPath checker 2048 p88064 p90112 :=
  checkedStages checker pages rows [11] _ _ edge43
private theorem path44 : CheckedPath checker 2048 p90112 p92160 :=
  checkedStages checker pages rows [11] _ _ edge44
private theorem path45 : CheckedPath checker 2048 p92160 p94208 :=
  checkedStages checker pages rows [11] _ _ edge45
private theorem path46 : CheckedPath checker 2048 p94208 p96256 :=
  checkedStages checker pages rows [11] _ _ edge46
private theorem path47 : CheckedPath checker 2048 p96256 checkp98304 :=
  checkedStages checker pages rows [11] _ _ edge47

theorem span2 : CheckedPath checker 32768 checkp65536 checkp98304 := by
  have joined32 := path32
  have joined33 := CheckedPath.join joined32 path33
  have joined34 := CheckedPath.join joined33 path34
  have joined35 := CheckedPath.join joined34 path35
  have joined36 := CheckedPath.join joined35 path36
  have joined37 := CheckedPath.join joined36 path37
  have joined38 := CheckedPath.join joined37 path38
  have joined39 := CheckedPath.join joined38 path39
  have joined40 := CheckedPath.join joined39 path40
  have joined41 := CheckedPath.join joined40 path41
  have joined42 := CheckedPath.join joined41 path42
  have joined43 := CheckedPath.join joined42 path43
  have joined44 := CheckedPath.join joined43 path44
  have joined45 := CheckedPath.join joined44 path45
  have joined46 := CheckedPath.join joined45 path46
  have joined47 := CheckedPath.join joined46 path47
  exact joined47

end Roadmap45.R4SCopy.K2Long
