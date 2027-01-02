import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row1792 : Checked (rowOK checker pages) 1792 32 :=
  .block 1792 32 (by decide +kernel)
private def prefix32 := row1792
private theorem row1824 : Checked (rowOK checker pages) 1824 32 :=
  .block 1824 32 (by decide +kernel)
private def prefix64 := Checked.join 1792 32 32 prefix32 row1824
private theorem row1856 : Checked (rowOK checker pages) 1856 32 :=
  .block 1856 32 (by decide +kernel)
private def prefix96 := Checked.join 1792 64 32 prefix64 row1856
private theorem row1888 : Checked (rowOK checker pages) 1888 32 :=
  .block 1888 32 (by decide +kernel)
private def prefix128 := Checked.join 1792 96 32 prefix96 row1888
theorem rows1792 : Checked (rowOK checker pages) 1792 128 := prefix128

end Roadmap45.R4SCopy.K2Long
