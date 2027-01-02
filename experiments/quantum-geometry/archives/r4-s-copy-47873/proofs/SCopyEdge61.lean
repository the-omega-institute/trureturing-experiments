import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p124928 : Result := .inr ⟨101, ⟨357809422947702892198, 8834197130634676738157625560632577905052404302800243768422356879171474773⟩⟩
private def p126976 : Result := .inr ⟨42, ⟨24593450686728967954745131357541, 128554487755677498908446076684523401564400472893616006599366037⟩⟩

theorem edge61 : stages (checker.states+1) pages [11] p124928 = some p126976 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
