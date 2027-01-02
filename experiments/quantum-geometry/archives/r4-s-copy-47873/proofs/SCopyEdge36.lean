import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p73728 : Result := .inr ⟨91, ⟨521225635967039199286796242916483058380458814496462754203429423896233, 5137928200140405821756758⟩⟩
def p75776 : Result := .inr ⟨101, ⟨19, 162962173565517148697984550235549660680005947461855922268928963443706541901011361218221659477⟩⟩

theorem edge36 : stages (checker.states+1) pages [11] p73728 = some p75776 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
