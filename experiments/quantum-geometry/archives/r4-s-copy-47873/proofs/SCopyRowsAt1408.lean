import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row1408 : Checked (rowOK checker pages) 1408 32 :=
  .block 1408 32 (by decide +kernel)
private def prefix32 := row1408
private theorem row1440 : Checked (rowOK checker pages) 1440 32 :=
  .block 1440 32 (by decide +kernel)
private def prefix64 := Checked.join 1408 32 32 prefix32 row1440
private theorem row1472 : Checked (rowOK checker pages) 1472 32 :=
  .block 1472 32 (by decide +kernel)
private def prefix96 := Checked.join 1408 64 32 prefix64 row1472
private theorem row1504 : Checked (rowOK checker pages) 1504 32 :=
  .block 1504 32 (by decide +kernel)
private def prefix128 := Checked.join 1408 96 32 prefix96 row1504
theorem rows1408 : Checked (rowOK checker pages) 1408 128 := prefix128

end Roadmap45.R4SCopy.K2Long
