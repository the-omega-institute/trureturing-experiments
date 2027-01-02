import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p122880 : Result := .inr ⟨91, ⟨28352847474612822641360690212960895597012233856614, 94778046577085214117607772993645081596880230⟩⟩
def p124928 : Result := .inr ⟨101, ⟨357809422947702892198, 8834197130634676738157625560632577905052404302800243768422356879171474773⟩⟩

theorem edge60 : stages (checker.states+1) pages [11] p122880 = some p124928 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
