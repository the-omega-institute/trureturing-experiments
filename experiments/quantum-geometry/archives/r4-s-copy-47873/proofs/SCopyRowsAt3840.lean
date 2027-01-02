import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row3840 : Checked (rowOK checker pages) 3840 32 :=
  .block 3840 32 (by decide +kernel)
private def prefix32 := row3840
private theorem row3872 : Checked (rowOK checker pages) 3872 32 :=
  .block 3872 32 (by decide +kernel)
private def prefix64 := Checked.join 3840 32 32 prefix32 row3872
private theorem row3904 : Checked (rowOK checker pages) 3904 32 :=
  .block 3904 32 (by decide +kernel)
private def prefix96 := Checked.join 3840 64 32 prefix64 row3904
private theorem row3936 : Checked (rowOK checker pages) 3936 32 :=
  .block 3936 32 (by decide +kernel)
private def prefix128 := Checked.join 3840 96 32 prefix96 row3936
theorem rows3840 : Checked (rowOK checker pages) 3840 128 := prefix128

end Roadmap45.R4SCopy.K2Long
