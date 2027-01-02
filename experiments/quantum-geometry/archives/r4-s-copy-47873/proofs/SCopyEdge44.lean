import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p90112 : Result := .inr ⟨36, ⟨146711973632108634651167521295252846393932179625862209887250104641383870894477584725, 21474743637⟩⟩
def p92160 : Result := .inr ⟨59, ⟨5068117, 528405266782511212598348734293127315141570929570880586812950638675599866472455349115221⟩⟩

theorem edge44 : stages (checker.states+1) pages [11] p90112 = some p92160 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
