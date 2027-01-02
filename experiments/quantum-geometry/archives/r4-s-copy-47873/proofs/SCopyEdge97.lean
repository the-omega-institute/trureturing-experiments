import SCopyK2Pages
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)
private def p198656 : Result := .inr ⟨170, ⟨462941361304745731028738463477171591660222622652275093, 33699280254236415153824229912723466390774046438517070743539543266646⟩⟩
private def p200704 : Result := .inr ⟨79, ⟨125876813467055470075163953085182072672200908872709619286627674, 803430095545854288805959737149392607625481873094069026727258⟩⟩

theorem edge97 : stages (checker.states+1) pages [11] p198656 = some p200704 := by decide +kernel

end Roadmap45.R4SCopy.K2Long
