import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p204800 : Result := .inr ⟨170, ⟨8541486249682330597443216600338152103227477508189265010507817686712080725, 467671460644364588768787520566318158191466423866709⟩⟩
def p206848 : Result := .inr ⟨73, ⟨31814695046254343703762656414052908515181901516762347017835207317, 803430095545854288805959737149391894737036093849897499253413⟩⟩

theorem edge100 : stages (checker.states+1) pages [11] p204800 = some p206848 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
