import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row2816 : Checked (rowOK checker pages) 2816 32 :=
  .block 2816 32 (by decide +kernel)
private def prefix32 := row2816
private theorem row2848 : Checked (rowOK checker pages) 2848 32 :=
  .block 2848 32 (by decide +kernel)
private def prefix64 := Checked.join 2816 32 32 prefix32 row2848
private theorem row2880 : Checked (rowOK checker pages) 2880 32 :=
  .block 2880 32 (by decide +kernel)
private def prefix96 := Checked.join 2816 64 32 prefix64 row2880
private theorem row2912 : Checked (rowOK checker pages) 2912 32 :=
  .block 2912 32 (by decide +kernel)
private def prefix128 := Checked.join 2816 96 32 prefix96 row2912
theorem rows2816 : Checked (rowOK checker pages) 2816 128 := prefix128

end Roadmap45.R4SCopy.K2Long
