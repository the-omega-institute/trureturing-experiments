import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p83968 : Result := .inr ⟨92, ⟨9646028960399596352703932387240834734939731651416870344180200953137701617153443854898518, 278527⟩⟩
private def p86016 : Result := .inr ⟨35, ⟨1267285, 2486605431602739695708992770928186961059661063565916779721643197173977883679133598569813⟩⟩

theorem edge41 : stages (checker.states+1) pages [11] p83968 = some p86016 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
