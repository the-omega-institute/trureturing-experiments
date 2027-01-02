import SCopyK2Pages

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
private theorem row1920 : Checked (rowOK checker pages) 1920 32 :=
  .block 1920 32 (by decide +kernel)
private def prefix32 := row1920
private theorem row1952 : Checked (rowOK checker pages) 1952 32 :=
  .block 1952 32 (by decide +kernel)
private def prefix64 := Checked.join 1920 32 32 prefix32 row1952
private theorem row1984 : Checked (rowOK checker pages) 1984 32 :=
  .block 1984 32 (by decide +kernel)
private def prefix96 := Checked.join 1920 64 32 prefix64 row1984
private theorem row2016 : Checked (rowOK checker pages) 2016 32 :=
  .block 2016 32 (by decide +kernel)
private def prefix128 := Checked.join 1920 96 32 prefix96 row2016
theorem rows1920 : Checked (rowOK checker pages) 1920 128 := prefix128

end Roadmap45.R4SCopy.K2Long
