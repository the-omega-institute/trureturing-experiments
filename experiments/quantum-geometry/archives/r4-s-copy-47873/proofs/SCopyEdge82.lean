import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p167936 : Result := .inr ⟨141, ⟨8366570149558264102296226572369402602434195446056023161180986814065302, 425344715626456117005404435504315061589⟩⟩
def p169984 : Result := .inr ⟨83, ⟨6993142022173097377651549843382417326918166121, 3290849671355819166955047606548916132376152116087926915038026137⟩⟩

theorem edge82 : stages (checker.states+1) pages [11] p167936 = some p169984 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
