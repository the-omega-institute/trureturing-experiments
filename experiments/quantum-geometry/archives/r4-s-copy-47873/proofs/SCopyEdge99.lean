import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p202752 : Result := .inr ⟨121, ⟨83103143253, 10220799063575617965493987001076870660735241085824542337697000704500500204212146496423013046492436961645213149797⟩⟩
private def p204800 : Result := .inr ⟨170, ⟨8541486249682330597443216600338152103227477508189265010507817686712080725, 467671460644364588768787520566318158191466423866709⟩⟩

theorem edge99 : stages (checker.states+1) pages [11] p202752 = some p204800 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
