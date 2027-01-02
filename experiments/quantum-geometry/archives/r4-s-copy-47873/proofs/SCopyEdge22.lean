import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p45056 : Result := .inr ⟨101, ⟨121357306228729500344014859909215020836213424464013451221414, 25961372052778810908087173640448599⟩⟩
def p47104 : Result := .inr ⟨38, ⟨22289886417679705685, 141347154090154827810522008970121247253183541278865022199110381200204977493⟩⟩

theorem edge22 : stages (checker.states+1) pages [11] p45056 = some p47104 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
