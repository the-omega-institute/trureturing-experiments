import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p88064 : Result := .inr ⟨35, ⟨432541537079921349293834506682537190595319398, 7307476593932591351201954051050700034261380602266⟩⟩
private def p90112 : Result := .inr ⟨36, ⟨146711973632108634651167521295252846393932179625862209887250104641383870894477584725, 21474743637⟩⟩

theorem edge43 : stages (checker.states+1) pages [11] p88064 = some p90112 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
