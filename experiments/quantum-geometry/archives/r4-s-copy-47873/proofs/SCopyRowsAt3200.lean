import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row3200 : Checked (rowOK checker pages) 3200 32 :=
  .block 3200 32 (by decide +kernel)
private def prefix32 := row3200
private theorem row3232 : Checked (rowOK checker pages) 3232 32 :=
  .block 3232 32 (by decide +kernel)
private def prefix64 := Checked.join 3200 32 32 prefix32 row3232
private theorem row3264 : Checked (rowOK checker pages) 3264 32 :=
  .block 3264 32 (by decide +kernel)
private def prefix96 := Checked.join 3200 64 32 prefix64 row3264
private theorem row3296 : Checked (rowOK checker pages) 3296 32 :=
  .block 3296 32 (by decide +kernel)
private def prefix128 := Checked.join 3200 96 32 prefix96 row3296
theorem rows3200 : Checked (rowOK checker pages) 3200 128 := prefix128

end Roadmap45.R4SCopy.K2Long
