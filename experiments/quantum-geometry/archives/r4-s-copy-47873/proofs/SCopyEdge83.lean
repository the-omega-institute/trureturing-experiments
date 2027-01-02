import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p169984 : Result := .inr ⟨83, ⟨6993142022173097377651549843382417326918166121, 3290849671355819166955047606548916132376152116087926915038026137⟩⟩
private def p172032 : Result := .inr ⟨137, ⟨39114343034809568512647400982094160835231609392024301736938902554772560812890862728336730, 5017485789312018896282⟩⟩

theorem edge83 : stages (checker.states+1) pages [11] p169984 = some p172032 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
