import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
def p12288 : Result := .inr ⟨59, ⟨1754209139236831259854302913697799686919378261, 1552843515119125129926254114599636746881860983125⟩⟩
def p14336 : Result := .inr ⟨76, ⟨2118602475599995143018201418877426476431322751412763275536094963586389, 1284482050035105566923177⟩⟩

theorem edge6 : stages (checker.states+1) pages [11] p12288 = some p14336 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
