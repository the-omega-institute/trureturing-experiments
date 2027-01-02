import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p219136 : Result := .inr ⟨204, ⟨1724592324478397202567935608651673365101500006, 971287386760831724708859959119706997551989091841348170661063690390465795311513527910⟩⟩
private def p221184 : Result := .inr ⟨67, ⟨10571713924413100044110325772492271754185846262535918212089430147866968188823368065986907716431731029, 633794592454106619204307604821⟩⟩

theorem edge107 : stages (checker.states+1) pages [11] p219136 = some p221184 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
