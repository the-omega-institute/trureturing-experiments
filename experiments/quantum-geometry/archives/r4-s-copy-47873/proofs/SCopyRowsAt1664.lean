import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row1664 : Checked (rowOK checker pages) 1664 32 :=
  .block 1664 32 (by decide +kernel)
private def prefix32 := row1664
private theorem row1696 : Checked (rowOK checker pages) 1696 32 :=
  .block 1696 32 (by decide +kernel)
private def prefix64 := Checked.join 1664 32 32 prefix32 row1696
private theorem row1728 : Checked (rowOK checker pages) 1728 32 :=
  .block 1728 32 (by decide +kernel)
private def prefix96 := Checked.join 1664 64 32 prefix64 row1728
private theorem row1760 : Checked (rowOK checker pages) 1760 32 :=
  .block 1760 32 (by decide +kernel)
private def prefix128 := Checked.join 1664 96 32 prefix96 row1760
theorem rows1664 : Checked (rowOK checker pages) 1664 128 := prefix128

end Roadmap45.R4SCopy.K2Long
