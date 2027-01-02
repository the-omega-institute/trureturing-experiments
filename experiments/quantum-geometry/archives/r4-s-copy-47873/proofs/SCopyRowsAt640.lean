import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row640 : Checked (rowOK checker pages) 640 32 :=
  .block 640 32 (by decide +kernel)
private def prefix32 := row640
private theorem row672 : Checked (rowOK checker pages) 672 32 :=
  .block 672 32 (by decide +kernel)
private def prefix64 := Checked.join 640 32 32 prefix32 row672
private theorem row704 : Checked (rowOK checker pages) 704 32 :=
  .block 704 32 (by decide +kernel)
private def prefix96 := Checked.join 640 64 32 prefix64 row704
private theorem row736 : Checked (rowOK checker pages) 736 32 :=
  .block 736 32 (by decide +kernel)
private def prefix128 := Checked.join 640 96 32 prefix96 row736
theorem rows640 : Checked (rowOK checker pages) 640 128 := prefix128

end Roadmap45.R4SCopy.K2Long
