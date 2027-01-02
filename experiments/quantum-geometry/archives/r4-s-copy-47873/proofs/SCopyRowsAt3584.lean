import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row3584 : Checked (rowOK checker pages) 3584 32 :=
  .block 3584 32 (by decide +kernel)
private def prefix32 := row3584
private theorem row3616 : Checked (rowOK checker pages) 3616 32 :=
  .block 3616 32 (by decide +kernel)
private def prefix64 := Checked.join 3584 32 32 prefix32 row3616
private theorem row3648 : Checked (rowOK checker pages) 3648 32 :=
  .block 3648 32 (by decide +kernel)
private def prefix96 := Checked.join 3584 64 32 prefix64 row3648
private theorem row3680 : Checked (rowOK checker pages) 3680 32 :=
  .block 3680 32 (by decide +kernel)
private def prefix128 := Checked.join 3584 96 32 prefix96 row3680
theorem rows3584 : Checked (rowOK checker pages) 3584 128 := prefix128

end Roadmap45.R4SCopy.K2Long
