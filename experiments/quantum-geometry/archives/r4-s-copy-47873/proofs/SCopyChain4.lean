import SCopyK2Points
import SCopyEdge64
import SCopyEdge65
import SCopyEdge66
import SCopyEdge67
import SCopyEdge68
import SCopyEdge69
import SCopyEdge70
import SCopyEdge71
import SCopyEdge72
import SCopyEdge73
import SCopyEdge74
import SCopyEdge75
import SCopyEdge76
import SCopyEdge77
import SCopyEdge78
import SCopyEdge79

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)

private theorem path64 : CheckedPath checker 2048 checkp131072 p133120 :=
  checkedStages checker pages rows [11] _ _ edge64
private theorem path65 : CheckedPath checker 2048 p133120 p135168 :=
  checkedStages checker pages rows [11] _ _ edge65
private theorem path66 : CheckedPath checker 2048 p135168 p137216 :=
  checkedStages checker pages rows [11] _ _ edge66
private theorem path67 : CheckedPath checker 2048 p137216 p139264 :=
  checkedStages checker pages rows [11] _ _ edge67
private theorem path68 : CheckedPath checker 2048 p139264 p141312 :=
  checkedStages checker pages rows [11] _ _ edge68
private theorem path69 : CheckedPath checker 2048 p141312 p143360 :=
  checkedStages checker pages rows [11] _ _ edge69
private theorem path70 : CheckedPath checker 2048 p143360 p145408 :=
  checkedStages checker pages rows [11] _ _ edge70
private theorem path71 : CheckedPath checker 2048 p145408 p147456 :=
  checkedStages checker pages rows [11] _ _ edge71
private theorem path72 : CheckedPath checker 2048 p147456 p149504 :=
  checkedStages checker pages rows [11] _ _ edge72
private theorem path73 : CheckedPath checker 2048 p149504 p151552 :=
  checkedStages checker pages rows [11] _ _ edge73
private theorem path74 : CheckedPath checker 2048 p151552 p153600 :=
  checkedStages checker pages rows [11] _ _ edge74
private theorem path75 : CheckedPath checker 2048 p153600 p155648 :=
  checkedStages checker pages rows [11] _ _ edge75
private theorem path76 : CheckedPath checker 2048 p155648 p157696 :=
  checkedStages checker pages rows [11] _ _ edge76
private theorem path77 : CheckedPath checker 2048 p157696 p159744 :=
  checkedStages checker pages rows [11] _ _ edge77
private theorem path78 : CheckedPath checker 2048 p159744 p161792 :=
  checkedStages checker pages rows [11] _ _ edge78
private theorem path79 : CheckedPath checker 2048 p161792 checkp163840 :=
  checkedStages checker pages rows [11] _ _ edge79

theorem span4 : CheckedPath checker 32768 checkp131072 checkp163840 := by
  have joined64 := path64
  have joined65 := CheckedPath.join joined64 path65
  have joined66 := CheckedPath.join joined65 path66
  have joined67 := CheckedPath.join joined66 path67
  have joined68 := CheckedPath.join joined67 path68
  have joined69 := CheckedPath.join joined68 path69
  have joined70 := CheckedPath.join joined69 path70
  have joined71 := CheckedPath.join joined70 path71
  have joined72 := CheckedPath.join joined71 path72
  have joined73 := CheckedPath.join joined72 path73
  have joined74 := CheckedPath.join joined73 path74
  have joined75 := CheckedPath.join joined74 path75
  have joined76 := CheckedPath.join joined75 path76
  have joined77 := CheckedPath.join joined76 path77
  have joined78 := CheckedPath.join joined77 path78
  have joined79 := CheckedPath.join joined78 path79
  exact joined79

end Roadmap45.R4SCopy.K2Long
