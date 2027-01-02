import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row1024 : Checked (rowOK checker pages) 1024 32 :=
  .block 1024 32 (by decide +kernel)
private def prefix32 := row1024
private theorem row1056 : Checked (rowOK checker pages) 1056 32 :=
  .block 1056 32 (by decide +kernel)
private def prefix64 := Checked.join 1024 32 32 prefix32 row1056
private theorem row1088 : Checked (rowOK checker pages) 1088 32 :=
  .block 1088 32 (by decide +kernel)
private def prefix96 := Checked.join 1024 64 32 prefix64 row1088
private theorem row1120 : Checked (rowOK checker pages) 1120 32 :=
  .block 1120 32 (by decide +kernel)
private def prefix128 := Checked.join 1024 96 32 prefix96 row1120
theorem rows1024 : Checked (rowOK checker pages) 1024 128 := prefix128

end Roadmap45.R4SCopy.K2Long
