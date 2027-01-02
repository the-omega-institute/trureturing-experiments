import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row0 : Checked (rowOK checker pages) 0 32 :=
  .block 0 32 (by decide +kernel)
private def prefix32 := row0
private theorem row32 : Checked (rowOK checker pages) 32 32 :=
  .block 32 32 (by decide +kernel)
private def prefix64 := Checked.join 0 32 32 prefix32 row32
private theorem row64 : Checked (rowOK checker pages) 64 32 :=
  .block 64 32 (by decide +kernel)
private def prefix96 := Checked.join 0 64 32 prefix64 row64
private theorem row96 : Checked (rowOK checker pages) 96 32 :=
  .block 96 32 (by decide +kernel)
private def prefix128 := Checked.join 0 96 32 prefix96 row96
theorem rows0 : Checked (rowOK checker pages) 0 128 := prefix128

end Roadmap45.R4SCopy.K2Long
