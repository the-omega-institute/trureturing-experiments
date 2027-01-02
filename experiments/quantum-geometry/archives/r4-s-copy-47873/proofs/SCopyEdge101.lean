import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p206848 : Result := .inr ⟨73, ⟨31814695046254343703762656414052908515181901516762347017835207317, 803430095545854288805959737149391894737036093849897499253413⟩⟩
private def p208896 : Result := .inr ⟨102, ⟨5133717, 42869138395551468735143291654564721808674689952993159201608388222429229546692514903075771782385469915611512847499351381⟩⟩

theorem edge101 : stages (checker.states+1) pages [11] p206848 = some p208896 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
