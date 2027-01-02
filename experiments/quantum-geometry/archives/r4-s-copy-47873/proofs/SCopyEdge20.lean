import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p40960 : Result := .inr ⟨48, ⟨155827947438166100970704253380275606767703081471721357618729161356186640271306411035940271, 20479⟩⟩
def p43008 : Result := .inr ⟨75, ⟨332144138585, 8062824505348376657079295872392703014347451202152049665638522939323338410658784870⟩⟩

theorem edge20 : stages (checker.states+1) pages [11] p40960 = some p43008 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
