import CheckerContinuationKernel
set_option autoImplicit false
namespace Roadmap45.CheckerContinuation
open CheckerPrefix
open D5.S0.Computability.WordNetwork
def m39_1 : CertifiedMove :=
  ⟨⟨39, 1, 1, .left, 46⟩, rom _ (by decide +kernel)⟩
def m46_1 : CertifiedMove :=
  ⟨⟨46, 1, 1, .right, 36⟩, rom _ (by decide +kernel)⟩
def m36_1 : CertifiedMove :=
  ⟨⟨36, 1, 1, .right, 39⟩, rom _ (by decide +kernel)⟩
def m39_2 : CertifiedMove :=
  ⟨⟨39, 2, 2, .left, 47⟩, rom _ (by decide +kernel)⟩
def m47_1 : CertifiedMove :=
  ⟨⟨47, 1, 2, .right, 36⟩, rom _ (by decide +kernel)⟩
def m36_2 : CertifiedMove :=
  ⟨⟨36, 2, 2, .right, 39⟩, rom _ (by decide +kernel)⟩
def m46_2 : CertifiedMove :=
  ⟨⟨46, 2, 1, .right, 36⟩, rom _ (by decide +kernel)⟩
def m47_2 : CertifiedMove :=
  ⟨⟨47, 2, 2, .right, 36⟩, rom _ (by decide +kernel)⟩
def m39_3 : CertifiedMove :=
  ⟨⟨39, 3, 3, .left, 48⟩, rom _ (by decide +kernel)⟩
def m48_2 : CertifiedMove :=
  ⟨⟨48, 2, 3, .right, 36⟩, rom _ (by decide +kernel)⟩
def m36_3 : CertifiedMove :=
  ⟨⟨36, 3, 3, .right, 39⟩, rom _ (by decide +kernel)⟩
def m48_3 : CertifiedMove :=
  ⟨⟨48, 3, 3, .right, 36⟩, rom _ (by decide +kernel)⟩
def m39_0 : CertifiedMove :=
  ⟨⟨39, 0, 0, .left, 45⟩, rom _ (by decide +kernel)⟩
def m45_3 : CertifiedMove :=
  ⟨⟨45, 3, 0, .stay, 51⟩, rom _ (by decide +kernel)⟩
def m51_0 : CertifiedMove :=
  ⟨⟨51, 0, 0, .stay, 54⟩, rom _ (by decide +kernel)⟩
def m54_0 : CertifiedMove :=
  ⟨⟨54, 0, 0, .left, 57⟩, rom _ (by decide +kernel)⟩
def m57_3 : CertifiedMove :=
  ⟨⟨57, 3, 3, .stay, 60⟩, rom _ (by decide +kernel)⟩
def m60_3 : CertifiedMove :=
  ⟨⟨60, 3, 3, .left, 60⟩, rom _ (by decide +kernel)⟩
def m60_2 : CertifiedMove :=
  ⟨⟨60, 2, 2, .left, 60⟩, rom _ (by decide +kernel)⟩
def m60_1 : CertifiedMove :=
  ⟨⟨60, 1, 1, .left, 60⟩, rom _ (by decide +kernel)⟩
def m60_0 : CertifiedMove :=
  ⟨⟨60, 0, 0, .right, 63⟩, rom _ (by decide +kernel)⟩
def m63_3 : CertifiedMove :=
  ⟨⟨63, 3, 3, .stay, 66⟩, rom _ (by decide +kernel)⟩
def m66_3 : CertifiedMove :=
  ⟨⟨66, 3, 3, .stay, 71⟩, rom _ (by decide +kernel)⟩
def m71_3 : CertifiedMove :=
  ⟨⟨71, 3, 3, .right, 76⟩, rom _ (by decide +kernel)⟩
def m76_2 : CertifiedMove :=
  ⟨⟨76, 2, 2, .right, 76⟩, rom _ (by decide +kernel)⟩
def m76_1 : CertifiedMove :=
  ⟨⟨76, 1, 1, .right, 76⟩, rom _ (by decide +kernel)⟩
#print axioms m76_1
end Roadmap45.CheckerContinuation
