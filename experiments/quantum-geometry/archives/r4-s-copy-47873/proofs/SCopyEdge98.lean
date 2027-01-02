import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p200704 : Result := .inr ⟨79, ⟨125876813467055470075163953085182072672200908872709619286627674, 803430095545854288805959737149392607625481873094069026727258⟩⟩
def p202752 : Result := .inr ⟨121, ⟨83103143253, 10220799063575617965493987001076870660735241085824542337697000704500500204212146496423013046492436961645213149797⟩⟩

theorem edge98 : stages (checker.states+1) pages [11] p200704 = some p202752 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
