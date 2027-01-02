import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p172032 : Result := .inr ⟨137, ⟨39114343034809568512647400982094160835231609392024301736938902554772560812890862728336730, 5017485789312018896282⟩⟩
def p174080 : Result := .inr ⟨68, ⟨22921904970994997959509, 63654290178757867910522057839002396092731250632781131679825021351286908728199077378217301⟩⟩

theorem edge84 : stages (checker.states+1) pages [11] p172032 = some p174080 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
