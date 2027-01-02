import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p63488 : Result := .inr ⟨91, ⟨28354273190694599936246740960602789750905262155494, 94778046577085214117607772993645081596880230⟩⟩
private def p65536 : Result := .inr ⟨101, ⟨358097344270893930837, 8834197130634676738157625560632577905052404302838022779062274339097630037⟩⟩

theorem edge31 : stages (checker.states+1) pages [11] p63488 = some p65536 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
