import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row3072 : Checked (rowOK checker pages) 3072 32 :=
  .block 3072 32 (by decide +kernel)
private def prefix32 := row3072
private theorem row3104 : Checked (rowOK checker pages) 3104 32 :=
  .block 3104 32 (by decide +kernel)
private def prefix64 := Checked.join 3072 32 32 prefix32 row3104
private theorem row3136 : Checked (rowOK checker pages) 3136 32 :=
  .block 3136 32 (by decide +kernel)
private def prefix96 := Checked.join 3072 64 32 prefix64 row3136
private theorem row3168 : Checked (rowOK checker pages) 3168 32 :=
  .block 3168 32 (by decide +kernel)
private def prefix128 := Checked.join 3072 96 32 prefix96 row3168
theorem rows3072 : Checked (rowOK checker pages) 3072 128 := prefix128

end Roadmap45.R4SCopy.K2Long
