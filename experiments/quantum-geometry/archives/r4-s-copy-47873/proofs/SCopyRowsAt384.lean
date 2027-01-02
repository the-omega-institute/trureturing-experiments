import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row384 : Checked (rowOK checker pages) 384 32 :=
  .block 384 32 (by decide +kernel)
private def prefix32 := row384
private theorem row416 : Checked (rowOK checker pages) 416 32 :=
  .block 416 32 (by decide +kernel)
private def prefix64 := Checked.join 384 32 32 prefix32 row416
private theorem row448 : Checked (rowOK checker pages) 448 32 :=
  .block 448 32 (by decide +kernel)
private def prefix96 := Checked.join 384 64 32 prefix64 row448
private theorem row480 : Checked (rowOK checker pages) 480 32 :=
  .block 480 32 (by decide +kernel)
private def prefix128 := Checked.join 384 96 32 prefix96 row480
theorem rows384 : Checked (rowOK checker pages) 384 128 := prefix128

end Roadmap45.R4SCopy.K2Long
