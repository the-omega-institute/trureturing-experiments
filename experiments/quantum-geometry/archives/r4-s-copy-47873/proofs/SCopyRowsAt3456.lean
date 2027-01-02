import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row3456 : Checked (rowOK checker pages) 3456 32 :=
  .block 3456 32 (by decide +kernel)
private def prefix32 := row3456
private theorem row3488 : Checked (rowOK checker pages) 3488 32 :=
  .block 3488 32 (by decide +kernel)
private def prefix64 := Checked.join 3456 32 32 prefix32 row3488
private theorem row3520 : Checked (rowOK checker pages) 3520 32 :=
  .block 3520 32 (by decide +kernel)
private def prefix96 := Checked.join 3456 64 32 prefix64 row3520
private theorem row3552 : Checked (rowOK checker pages) 3552 32 :=
  .block 3552 32 (by decide +kernel)
private def prefix128 := Checked.join 3456 96 32 prefix96 row3552
theorem rows3456 : Checked (rowOK checker pages) 3456 128 := prefix128

end Roadmap45.R4SCopy.K2Long
