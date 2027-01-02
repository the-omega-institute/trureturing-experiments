import SCopyK2Points
import SCopyEdge48
import SCopyEdge49Renamed
import SCopyEdge50
import SCopyEdge51Renamed
import SCopyEdge52
import SCopyEdge53Renamed
import SCopyEdge54
import SCopyEdge55Renamed
import SCopyEdge56
import SCopyEdge57
import SCopyEdge58
import SCopyEdge59
import SCopyEdge60
import SCopyEdge61
import SCopyEdge62
import SCopyEdge63

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)

private theorem path48 : CheckedPath checker 2048 checkp98304 p100352 :=
  checkedStages checker pages rows [11] _ _ edge48
private theorem path49 : CheckedPath checker 2048 p100352 p102400 :=
  checkedStages checker pages rows [11] _ _ edge49
private theorem path50 : CheckedPath checker 2048 p102400 p104448 :=
  checkedStages checker pages rows [11] _ _ edge50
private theorem path51 : CheckedPath checker 2048 p104448 p106496 :=
  checkedStages checker pages rows [11] _ _ edge51
private theorem path52 : CheckedPath checker 2048 p106496 p108544 :=
  checkedStages checker pages rows [11] _ _ edge52
private theorem path53 : CheckedPath checker 2048 p108544 p110592 :=
  checkedStages checker pages rows [11] _ _ edge53
private theorem path54 : CheckedPath checker 2048 p110592 p112640 :=
  checkedStages checker pages rows [11] _ _ edge54
private theorem path55 : CheckedPath checker 2048 p112640 p114688 :=
  checkedStages checker pages rows [11] _ _ edge55
private theorem path56 : CheckedPath checker 2048 p114688 p116736 :=
  checkedStages checker pages rows [11] _ _ edge56
private theorem path57 : CheckedPath checker 2048 p116736 p118784 :=
  checkedStages checker pages rows [11] _ _ edge57
private theorem path58 : CheckedPath checker 2048 p118784 p120832 :=
  checkedStages checker pages rows [11] _ _ edge58
private theorem path59 : CheckedPath checker 2048 p120832 p122880 :=
  checkedStages checker pages rows [11] _ _ edge59
private theorem path60 : CheckedPath checker 2048 p122880 p124928 :=
  checkedStages checker pages rows [11] _ _ edge60
private theorem path61 : CheckedPath checker 2048 p124928 p126976 :=
  checkedStages checker pages rows [11] _ _ edge61
private theorem path62 : CheckedPath checker 2048 p126976 p129024 :=
  checkedStages checker pages rows [11] _ _ edge62
private theorem path63 : CheckedPath checker 2048 p129024 checkp131072 :=
  checkedStages checker pages rows [11] _ _ edge63

theorem span3 : CheckedPath checker 32768 checkp98304 checkp131072 := by
  have joined48 := path48
  have joined49 := CheckedPath.join joined48 path49
  have joined50 := CheckedPath.join joined49 path50
  have joined51 := CheckedPath.join joined50 path51
  have joined52 := CheckedPath.join joined51 path52
  have joined53 := CheckedPath.join joined52 path53
  have joined54 := CheckedPath.join joined53 path54
  have joined55 := CheckedPath.join joined54 path55
  have joined56 := CheckedPath.join joined55 path56
  have joined57 := CheckedPath.join joined56 path57
  have joined58 := CheckedPath.join joined57 path58
  have joined59 := CheckedPath.join joined58 path59
  have joined60 := CheckedPath.join joined59 path60
  have joined61 := CheckedPath.join joined60 path61
  have joined62 := CheckedPath.join joined61 path62
  have joined63 := CheckedPath.join joined62 path63
  exact joined63

end Roadmap45.R4SCopy.K2Long
