import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row2176 : Checked (rowOK checker pages) 2176 32 :=
  .block 2176 32 (by decide +kernel)
private def prefix32 := row2176
private theorem row2208 : Checked (rowOK checker pages) 2208 32 :=
  .block 2208 32 (by decide +kernel)
private def prefix64 := Checked.join 2176 32 32 prefix32 row2208
private theorem row2240 : Checked (rowOK checker pages) 2240 32 :=
  .block 2240 32 (by decide +kernel)
private def prefix96 := Checked.join 2176 64 32 prefix64 row2240
private theorem row2272 : Checked (rowOK checker pages) 2272 32 :=
  .block 2272 32 (by decide +kernel)
private def prefix128 := Checked.join 2176 96 32 prefix96 row2272
theorem rows2176 : Checked (rowOK checker pages) 2176 128 := prefix128

end Roadmap45.R4SCopy.K2Long
