import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row2560 : Checked (rowOK checker pages) 2560 32 :=
  .block 2560 32 (by decide +kernel)
private def prefix32 := row2560
private theorem row2592 : Checked (rowOK checker pages) 2592 32 :=
  .block 2592 32 (by decide +kernel)
private def prefix64 := Checked.join 2560 32 32 prefix32 row2592
private theorem row2624 : Checked (rowOK checker pages) 2624 32 :=
  .block 2624 32 (by decide +kernel)
private def prefix96 := Checked.join 2560 64 32 prefix64 row2624
private theorem row2656 : Checked (rowOK checker pages) 2656 32 :=
  .block 2656 32 (by decide +kernel)
private def prefix128 := Checked.join 2560 96 32 prefix96 row2656
theorem rows2560 : Checked (rowOK checker pages) 2560 128 := prefix128

end Roadmap45.R4SCopy.K2Long
