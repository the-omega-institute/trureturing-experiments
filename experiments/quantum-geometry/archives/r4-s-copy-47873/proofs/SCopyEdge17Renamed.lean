import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p34816 : Result := .inr ⟨101, ⟨2267632184685828944222426942602256172313179155370651001543538320319942158013781, 1407368799016362⟩⟩
private def p36864 : Result := .inr ⟨42, ⟨1329985836374, 2371411735155811019619934817299521054257994162436635910840178460891599228948080214⟩⟩

theorem edge17 : stages (checker.states+1) pages [11] p34816 = some p36864 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
