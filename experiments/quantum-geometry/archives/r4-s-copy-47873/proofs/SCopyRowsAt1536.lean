import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row1536 : Checked (rowOK checker pages) 1536 32 :=
  .block 1536 32 (by decide +kernel)
private def prefix32 := row1536
private theorem row1568 : Checked (rowOK checker pages) 1568 32 :=
  .block 1568 32 (by decide +kernel)
private def prefix64 := Checked.join 1536 32 32 prefix32 row1568
private theorem row1600 : Checked (rowOK checker pages) 1600 32 :=
  .block 1600 32 (by decide +kernel)
private def prefix96 := Checked.join 1536 64 32 prefix64 row1600
private theorem row1632 : Checked (rowOK checker pages) 1632 32 :=
  .block 1632 32 (by decide +kernel)
private def prefix128 := Checked.join 1536 96 32 prefix96 row1632
theorem rows1536 : Checked (rowOK checker pages) 1536 128 := prefix128

end Roadmap45.R4SCopy.K2Long
