import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p86016 : Result := .inr ⟨35, ⟨1267285, 2486605431602739695708992770928186961059661063565916779721643197173977883679133598569813⟩⟩
def p88064 : Result := .inr ⟨35, ⟨432541537079921349293834506682537190595319398, 7307476593932591351201954051050700034261380602266⟩⟩

theorem edge42 : stages (checker.states+1) pages [11] p86016 = some p88064 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
