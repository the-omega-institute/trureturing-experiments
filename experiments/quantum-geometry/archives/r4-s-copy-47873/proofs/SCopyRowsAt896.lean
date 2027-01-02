import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row896 : Checked (rowOK checker pages) 896 32 :=
  .block 896 32 (by decide +kernel)
private def prefix32 := row896
private theorem row928 : Checked (rowOK checker pages) 928 32 :=
  .block 928 32 (by decide +kernel)
private def prefix64 := Checked.join 896 32 32 prefix32 row928
private theorem row960 : Checked (rowOK checker pages) 960 32 :=
  .block 960 32 (by decide +kernel)
private def prefix96 := Checked.join 896 64 32 prefix64 row960
private theorem row992 : Checked (rowOK checker pages) 992 32 :=
  .block 992 32 (by decide +kernel)
private def prefix128 := Checked.join 896 96 32 prefix96 row992
theorem rows896 : Checked (rowOK checker pages) 896 128 := prefix128

end Roadmap45.R4SCopy.K2Long
