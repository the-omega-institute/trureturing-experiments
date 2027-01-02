import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row768 : Checked (rowOK checker pages) 768 32 :=
  .block 768 32 (by decide +kernel)
private def prefix32 := row768
private theorem row800 : Checked (rowOK checker pages) 800 32 :=
  .block 800 32 (by decide +kernel)
private def prefix64 := Checked.join 768 32 32 prefix32 row800
private theorem row832 : Checked (rowOK checker pages) 832 32 :=
  .block 832 32 (by decide +kernel)
private def prefix96 := Checked.join 768 64 32 prefix64 row832
private theorem row864 : Checked (rowOK checker pages) 864 32 :=
  .block 864 32 (by decide +kernel)
private def prefix128 := Checked.join 768 96 32 prefix96 row864
theorem rows768 : Checked (rowOK checker pages) 768 128 := prefix128

end Roadmap45.R4SCopy.K2Long
