import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row3712 : Checked (rowOK checker pages) 3712 32 :=
  .block 3712 32 (by decide +kernel)
private def prefix32 := row3712
private theorem row3744 : Checked (rowOK checker pages) 3744 32 :=
  .block 3744 32 (by decide +kernel)
private def prefix64 := Checked.join 3712 32 32 prefix32 row3744
private theorem row3776 : Checked (rowOK checker pages) 3776 32 :=
  .block 3776 32 (by decide +kernel)
private def prefix96 := Checked.join 3712 64 32 prefix64 row3776
private theorem row3808 : Checked (rowOK checker pages) 3808 32 :=
  .block 3808 32 (by decide +kernel)
private def prefix128 := Checked.join 3712 96 32 prefix96 row3808
theorem rows3712 : Checked (rowOK checker pages) 3712 128 := prefix128

end Roadmap45.R4SCopy.K2Long
