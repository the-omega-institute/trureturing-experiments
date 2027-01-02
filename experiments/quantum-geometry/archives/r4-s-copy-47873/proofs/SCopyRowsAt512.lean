import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row512 : Checked (rowOK checker pages) 512 32 :=
  .block 512 32 (by decide +kernel)
private def prefix32 := row512
private theorem row544 : Checked (rowOK checker pages) 544 32 :=
  .block 544 32 (by decide +kernel)
private def prefix64 := Checked.join 512 32 32 prefix32 row544
private theorem row576 : Checked (rowOK checker pages) 576 32 :=
  .block 576 32 (by decide +kernel)
private def prefix96 := Checked.join 512 64 32 prefix64 row576
private theorem row608 : Checked (rowOK checker pages) 608 32 :=
  .block 608 32 (by decide +kernel)
private def prefix128 := Checked.join 512 96 32 prefix96 row608
theorem rows512 : Checked (rowOK checker pages) 512 128 := prefix128

end Roadmap45.R4SCopy.K2Long
