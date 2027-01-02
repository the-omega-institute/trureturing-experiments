import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p61440 : Result := .inr ⟨60, ⟨31922868732779019968941230646326125093065318755387538063261784725, 84179815631100408983662728873⟩⟩
def p63488 : Result := .inr ⟨91, ⟨28354273190694599936246740960602789750905262155494, 94778046577085214117607772993645081596880230⟩⟩

theorem edge30 : stages (checker.states+1) pages [11] p61440 = some p63488 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
