import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row2048 : Checked (rowOK checker pages) 2048 32 :=
  .block 2048 32 (by decide +kernel)
private def prefix32 := row2048
private theorem row2080 : Checked (rowOK checker pages) 2080 32 :=
  .block 2080 32 (by decide +kernel)
private def prefix64 := Checked.join 2048 32 32 prefix32 row2080
private theorem row2112 : Checked (rowOK checker pages) 2112 32 :=
  .block 2112 32 (by decide +kernel)
private def prefix96 := Checked.join 2048 64 32 prefix64 row2112
private theorem row2144 : Checked (rowOK checker pages) 2144 32 :=
  .block 2144 32 (by decide +kernel)
private def prefix128 := Checked.join 2048 96 32 prefix96 row2144
theorem rows2048 : Checked (rowOK checker pages) 2048 128 := prefix128

end Roadmap45.R4SCopy.K2Long
