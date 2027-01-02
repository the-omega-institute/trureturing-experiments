import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p92160 : Result := .inr ⟨59, ⟨5068117, 528405266782511212598348734293127315141570929570880586812950638675599866472455349115221⟩⟩
private def p94208 : Result := .inr ⟨101, ⟨2238647060455510667918173966750045866488112559423032353156295261633061405939029, 1407368799016362⟩⟩

theorem edge45 : stages (checker.states+1) pages [11] p92160 = some p94208 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
