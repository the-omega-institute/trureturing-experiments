import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p81920 : Result := .inr ⟨59, ⟨93509171296206876296435029, 28644906909919060414464183396861648650152407708461447969326193272426⟩⟩
def p83968 : Result := .inr ⟨92, ⟨9646028960399596352703932387240834734939731651416870344180200953137701617153443854898518, 278527⟩⟩

theorem edge40 : stages (checker.states+1) pages [11] p81920 = some p83968 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
