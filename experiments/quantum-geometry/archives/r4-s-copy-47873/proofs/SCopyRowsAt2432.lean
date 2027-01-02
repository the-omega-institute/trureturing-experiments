import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row2432 : Checked (rowOK checker pages) 2432 32 :=
  .block 2432 32 (by decide +kernel)
private def prefix32 := row2432
private theorem row2464 : Checked (rowOK checker pages) 2464 32 :=
  .block 2464 32 (by decide +kernel)
private def prefix64 := Checked.join 2432 32 32 prefix32 row2464
private theorem row2496 : Checked (rowOK checker pages) 2496 32 :=
  .block 2496 32 (by decide +kernel)
private def prefix96 := Checked.join 2432 64 32 prefix64 row2496
private theorem row2528 : Checked (rowOK checker pages) 2528 32 :=
  .block 2528 32 (by decide +kernel)
private def prefix128 := Checked.join 2432 96 32 prefix96 row2528
theorem rows2432 : Checked (rowOK checker pages) 2432 128 := prefix128

end Roadmap45.R4SCopy.K2Long
