import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p126976 : Result := .inr ⟨42, ⟨24593450686728967954745131357541, 128554487755677498908446076684523401564400472893616006599366037⟩⟩
def p129024 : Result := .inr ⟨46, ⟨8373943732907564853467189210623584998810286383631942683324289616554585, 377787685324129574409557⟩⟩

theorem edge62 : stages (checker.states+1) pages [11] p126976 = some p129024 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
