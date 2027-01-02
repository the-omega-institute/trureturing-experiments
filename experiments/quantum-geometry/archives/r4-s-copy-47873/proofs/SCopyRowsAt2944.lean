import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row2944 : Checked (rowOK checker pages) 2944 32 :=
  .block 2944 32 (by decide +kernel)
private def prefix32 := row2944
private theorem row2976 : Checked (rowOK checker pages) 2976 32 :=
  .block 2976 32 (by decide +kernel)
private def prefix64 := Checked.join 2944 32 32 prefix32 row2976
private theorem row3008 : Checked (rowOK checker pages) 3008 32 :=
  .block 3008 32 (by decide +kernel)
private def prefix96 := Checked.join 2944 64 32 prefix64 row3008
private theorem row3040 : Checked (rowOK checker pages) 3040 32 :=
  .block 3040 32 (by decide +kernel)
private def prefix128 := Checked.join 2944 96 32 prefix96 row3040
theorem rows2944 : Checked (rowOK checker pages) 2944 128 := prefix128

end Roadmap45.R4SCopy.K2Long
