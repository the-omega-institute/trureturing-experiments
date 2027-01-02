import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p43008 : Result := .inr ⟨75, ⟨332144138585, 8062824505348376657079295872392703014347451202152049665638522939323338410658784870⟩⟩
private def p45056 : Result := .inr ⟨101, ⟨121357306228729500344014859909215020836213424464013451221414, 25961372052778810908087173640448599⟩⟩

theorem edge21 : stages (checker.states+1) pages [11] p43008 = some p45056 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
