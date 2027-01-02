import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row3328 : Checked (rowOK checker pages) 3328 32 :=
  .block 3328 32 (by decide +kernel)
private def prefix32 := row3328
private theorem row3360 : Checked (rowOK checker pages) 3360 32 :=
  .block 3360 32 (by decide +kernel)
private def prefix64 := Checked.join 3328 32 32 prefix32 row3360
private theorem row3392 : Checked (rowOK checker pages) 3392 32 :=
  .block 3392 32 (by decide +kernel)
private def prefix96 := Checked.join 3328 64 32 prefix64 row3392
private theorem row3424 : Checked (rowOK checker pages) 3424 32 :=
  .block 3424 32 (by decide +kernel)
private def prefix128 := Checked.join 3328 96 32 prefix96 row3424
theorem rows3328 : Checked (rowOK checker pages) 3328 128 := prefix128

end Roadmap45.R4SCopy.K2Long
