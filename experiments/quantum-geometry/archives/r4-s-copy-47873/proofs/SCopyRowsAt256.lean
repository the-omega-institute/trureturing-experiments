import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row256 : Checked (rowOK checker pages) 256 32 :=
  .block 256 32 (by decide +kernel)
private def prefix32 := row256
private theorem row288 : Checked (rowOK checker pages) 288 32 :=
  .block 288 32 (by decide +kernel)
private def prefix64 := Checked.join 256 32 32 prefix32 row288
private theorem row320 : Checked (rowOK checker pages) 320 32 :=
  .block 320 32 (by decide +kernel)
private def prefix96 := Checked.join 256 64 32 prefix64 row320
private theorem row352 : Checked (rowOK checker pages) 352 32 :=
  .block 352 32 (by decide +kernel)
private def prefix128 := Checked.join 256 96 32 prefix96 row352
theorem rows256 : Checked (rowOK checker pages) 256 128 := prefix128

end Roadmap45.R4SCopy.K2Long
