import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p53248 : Result := .inr ⟨75, ⟨6206536181020192911911978358101, 437086592253403631812502798414026621248815979215234431464346965⟩⟩
def p55296 : Result := .inr ⟨101, ⟨6584463800933949630859688929880159398293, 478902786059966306792371260689658677445363528542627157⟩⟩

theorem edge26 : stages (checker.states+1) pages [11] p53248 = some p55296 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
