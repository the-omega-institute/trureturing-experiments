import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p94208 : Result := .inr ⟨101, ⟨2238647060455510667918173966750045866488112559423032353156295261633061405939029, 1407368799016362⟩⟩
def p96256 : Result := .inr ⟨42, ⟨1328576621157, 2371411735155811019619934817245661698398266852918545512887613769455291454502622549⟩⟩

theorem edge46 : stages (checker.states+1) pages [11] p94208 = some p96256 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
