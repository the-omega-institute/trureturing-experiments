import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p174080 : Result := .inr ⟨68, ⟨22921904970994997959509, 63654290178757867910522057839002396092731250632781131679825021351286908728199077378217301⟩⟩
private def p176128 : Result := .inr ⟨105, ⟨4, 2555199765893904491373501350509163767927176807883324713933568616403514631960074315968456437279932106464547936923⟩⟩

theorem edge85 : stages (checker.states+1) pages [11] p174080 = some p176128 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
