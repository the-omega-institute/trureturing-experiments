import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row1280 : Checked (rowOK checker pages) 1280 32 :=
  .block 1280 32 (by decide +kernel)
private def prefix32 := row1280
private theorem row1312 : Checked (rowOK checker pages) 1312 32 :=
  .block 1312 32 (by decide +kernel)
private def prefix64 := Checked.join 1280 32 32 prefix32 row1312
private theorem row1344 : Checked (rowOK checker pages) 1344 32 :=
  .block 1344 32 (by decide +kernel)
private def prefix96 := Checked.join 1280 64 32 prefix64 row1344
private theorem row1376 : Checked (rowOK checker pages) 1376 32 :=
  .block 1376 32 (by decide +kernel)
private def prefix128 := Checked.join 1280 96 32 prefix96 row1376
theorem rows1280 : Checked (rowOK checker pages) 1280 128 := prefix128

end Roadmap45.R4SCopy.K2Long
