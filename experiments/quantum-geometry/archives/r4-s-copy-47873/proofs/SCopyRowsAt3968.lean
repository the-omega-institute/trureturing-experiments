import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row3968 : Checked (rowOK checker pages) 3968 32 :=
  .block 3968 32 (by decide +kernel)
private def prefix32 := row3968
private theorem row4000 : Checked (rowOK checker pages) 4000 8 :=
  .block 4000 8 (by decide +kernel)
private def prefix40 := Checked.join 3968 32 8 prefix32 row4000
theorem rows3968 : Checked (rowOK checker pages) 3968 40 := prefix40

end Roadmap45.R4SCopy.K2Long
