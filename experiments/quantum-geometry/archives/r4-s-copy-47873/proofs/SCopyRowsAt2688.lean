import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row2688 : Checked (rowOK checker pages) 2688 32 :=
  .block 2688 32 (by decide +kernel)
private def prefix32 := row2688
private theorem row2720 : Checked (rowOK checker pages) 2720 32 :=
  .block 2720 32 (by decide +kernel)
private def prefix64 := Checked.join 2688 32 32 prefix32 row2720
private theorem row2752 : Checked (rowOK checker pages) 2752 32 :=
  .block 2752 32 (by decide +kernel)
private def prefix96 := Checked.join 2688 64 32 prefix64 row2752
private theorem row2784 : Checked (rowOK checker pages) 2784 32 :=
  .block 2784 32 (by decide +kernel)
private def prefix128 := Checked.join 2688 96 32 prefix96 row2784
theorem rows2688 : Checked (rowOK checker pages) 2688 128 := prefix128

end Roadmap45.R4SCopy.K2Long
