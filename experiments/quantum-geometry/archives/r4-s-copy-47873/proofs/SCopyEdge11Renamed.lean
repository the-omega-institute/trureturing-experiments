import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p22528 : Result := .inr ⟨59, ⟨93490338701754580732319129, 28644906909919060415293499306475347362501609388976452902614327731814⟩⟩
private def p24576 : Result := .inr ⟨92, ⟨9615039840402161939712801670534049684744833917452392224808903332800875671182938951996758, 278527⟩⟩

theorem edge11 : stages (checker.states+1) pages [11] p22528 = some p24576 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
