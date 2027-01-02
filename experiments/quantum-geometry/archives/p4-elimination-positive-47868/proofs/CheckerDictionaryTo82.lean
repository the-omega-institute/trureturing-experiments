import CheckerDictionary0002
set_option autoImplicit false
namespace Roadmap45.CheckerContinuation
open CheckerPrefix
open D5.S0.Computability.WordNetwork
def m46_3 : CertifiedMove :=
  ⟨⟨46, 3, 1, .right, 36⟩, rom _ (by decide +kernel)⟩
def m87_1 : CertifiedMove :=
  ⟨⟨87, 1, 1, .stay, 92⟩, rom _ (by decide +kernel)⟩
def m92_1 : CertifiedMove :=
  ⟨⟨92, 1, 2, .right, 91⟩, rom _ (by decide +kernel)⟩
#print axioms m92_1
end Roadmap45.CheckerContinuation
