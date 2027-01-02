import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p196608 : Result := .inr ⟨102, ⟨93490263388405457891255897, 35460520157652781916467154419831318450140258638042553056224837368888136066675794485864887052186⟩⟩
def p198656 : Result := .inr ⟨170, ⟨462941361304745731028738463477171591660222622652275093, 33699280254236415153824229912723466390774046438517070743539543266646⟩⟩

theorem edge96 : stages (checker.states+1) pages [11] p196608 = some p198656 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
