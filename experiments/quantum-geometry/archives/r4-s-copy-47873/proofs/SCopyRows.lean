import SCopyRowsAt0
import SCopyRowsAt128
import SCopyRowsAt256
import SCopyRowsAt384
import SCopyRowsAt512
import SCopyRowsAt640
import SCopyRowsAt768
import SCopyRowsAt896
import SCopyRowsAt1024
import SCopyRowsAt1152
import SCopyRowsAt1280
import SCopyRowsAt1408
import SCopyRowsAt1536
import SCopyRowsAt1664
import SCopyRowsAt1792
import SCopyRowsAt1920
import SCopyRowsAt2048
import SCopyRowsAt2176
import SCopyRowsAt2304
import SCopyRowsAt2432
import SCopyRowsAt2560
import SCopyRowsAt2688
import SCopyRowsAt2816
import SCopyRowsAt2944
import SCopyRowsAt3072
import SCopyRowsAt3200
import SCopyRowsAt3328
import SCopyRowsAt3456
import SCopyRowsAt3584
import SCopyRowsAt3712
import SCopyRowsAt3840
import SCopyRowsAt3968

set_option autoImplicit false

namespace Roadmap45.R4SCopy.K2Long
open D5.S0.Computability.BinaryMachine.ControlQuotient (Checked)
open Roadmap45.IdentityCertificate (checker rowOK)
theorem rows : Checked (rowOK checker pages) 0 (checker.states+1) := by
  have past128 := rows0
  have past256 := Checked.join 0 128 128 past128 rows128
  have past384 := Checked.join 0 256 128 past256 rows256
  have past512 := Checked.join 0 384 128 past384 rows384
  have past640 := Checked.join 0 512 128 past512 rows512
  have past768 := Checked.join 0 640 128 past640 rows640
  have past896 := Checked.join 0 768 128 past768 rows768
  have past1024 := Checked.join 0 896 128 past896 rows896
  have past1152 := Checked.join 0 1024 128 past1024 rows1024
  have past1280 := Checked.join 0 1152 128 past1152 rows1152
  have past1408 := Checked.join 0 1280 128 past1280 rows1280
  have past1536 := Checked.join 0 1408 128 past1408 rows1408
  have past1664 := Checked.join 0 1536 128 past1536 rows1536
  have past1792 := Checked.join 0 1664 128 past1664 rows1664
  have past1920 := Checked.join 0 1792 128 past1792 rows1792
  have past2048 := Checked.join 0 1920 128 past1920 rows1920
  have past2176 := Checked.join 0 2048 128 past2048 rows2048
  have past2304 := Checked.join 0 2176 128 past2176 rows2176
  have past2432 := Checked.join 0 2304 128 past2304 rows2304
  have past2560 := Checked.join 0 2432 128 past2432 rows2432
  have past2688 := Checked.join 0 2560 128 past2560 rows2560
  have past2816 := Checked.join 0 2688 128 past2688 rows2688
  have past2944 := Checked.join 0 2816 128 past2816 rows2816
  have past3072 := Checked.join 0 2944 128 past2944 rows2944
  have past3200 := Checked.join 0 3072 128 past3072 rows3072
  have past3328 := Checked.join 0 3200 128 past3200 rows3200
  have past3456 := Checked.join 0 3328 128 past3328 rows3328
  have past3584 := Checked.join 0 3456 128 past3456 rows3456
  have past3712 := Checked.join 0 3584 128 past3584 rows3584
  have past3840 := Checked.join 0 3712 128 past3712 rows3712
  have past3968 := Checked.join 0 3840 128 past3840 rows3840
  have past4008 := Checked.join 0 3968 40 past3968 rows3968
  exact past4008

#print axioms rows

end Roadmap45.R4SCopy.K2Long
