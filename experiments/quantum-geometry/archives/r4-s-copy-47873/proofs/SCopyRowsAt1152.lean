import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row1152 : Checked (rowOK checker pages) 1152 32 :=
  .block 1152 32 (by decide +kernel)
private def prefix32 := row1152
private theorem row1184 : Checked (rowOK checker pages) 1184 32 :=
  .block 1184 32 (by decide +kernel)
private def prefix64 := Checked.join 1152 32 32 prefix32 row1184
private theorem row1216 : Checked (rowOK checker pages) 1216 32 :=
  .block 1216 32 (by decide +kernel)
private def prefix96 := Checked.join 1152 64 32 prefix64 row1216
private theorem row1248 : Checked (rowOK checker pages) 1248 32 :=
  .block 1248 32 (by decide +kernel)
private def prefix128 := Checked.join 1152 96 32 prefix96 row1248
theorem rows1152 : Checked (rowOK checker pages) 1152 128 := prefix128

end Roadmap45.R4SCopy.K2Long
