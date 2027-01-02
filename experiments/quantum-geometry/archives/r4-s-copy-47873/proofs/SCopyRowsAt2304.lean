import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row2304 : Checked (rowOK checker pages) 2304 32 :=
  .block 2304 32 (by decide +kernel)
private def prefix32 := row2304
private theorem row2336 : Checked (rowOK checker pages) 2336 32 :=
  .block 2336 32 (by decide +kernel)
private def prefix64 := Checked.join 2304 32 32 prefix32 row2336
private theorem row2368 : Checked (rowOK checker pages) 2368 32 :=
  .block 2368 32 (by decide +kernel)
private def prefix96 := Checked.join 2304 64 32 prefix64 row2368
private theorem row2400 : Checked (rowOK checker pages) 2400 32 :=
  .block 2400 32 (by decide +kernel)
private def prefix128 := Checked.join 2304 96 32 prefix96 row2400
theorem rows2304 : Checked (rowOK checker pages) 2304 128 := prefix128

end Roadmap45.R4SCopy.K2Long
