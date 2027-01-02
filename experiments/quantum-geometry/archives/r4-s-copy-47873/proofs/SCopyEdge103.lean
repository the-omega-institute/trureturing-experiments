import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p210944 : Result := .inr ⟨163, ⟨25116403699562615022184316673612198, 40739930001775847220314428908815032090801843684320841319954456674669614596421700390674060631⟩⟩
private def p212992 : Result := .inr ⟨67, ⟨27599036023132728100914423651243081088802068902, 237130709658406182790249013456959716202426651014097279320639234614936853020042854⟩⟩

theorem edge103 : stages (checker.states+1) pages [11] p210944 = some p212992 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
