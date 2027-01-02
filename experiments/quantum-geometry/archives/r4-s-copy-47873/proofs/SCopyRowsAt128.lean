import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row128 : Checked (rowOK checker pages) 128 32 :=
  .block 128 32 (by decide +kernel)
private def prefix32 := row128
private theorem row160 : Checked (rowOK checker pages) 160 32 :=
  .block 160 32 (by decide +kernel)
private def prefix64 := Checked.join 128 32 32 prefix32 row160
private theorem row192 : Checked (rowOK checker pages) 192 32 :=
  .block 192 32 (by decide +kernel)
private def prefix96 := Checked.join 128 64 32 prefix64 row192
private theorem row224 : Checked (rowOK checker pages) 224 32 :=
  .block 224 32 (by decide +kernel)
private def prefix128 := Checked.join 128 96 32 prefix96 row224
theorem rows128 : Checked (rowOK checker pages) 128 128 := prefix128

end Roadmap45.R4SCopy.K2Long
