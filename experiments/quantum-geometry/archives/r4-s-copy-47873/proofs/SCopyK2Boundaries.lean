import SCopyK2Capture
import SCopyRows
import SCopyPackedPath

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long

open D5.S0.Computability
open D5.S0.Rewriting.TypedSKExecutableAcceptance (checkingTarget)
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker checkStart)
open Roadmap45.R4SCopy.K2Capture (capturedK2)
open Roadmap45.R4SCopy.Request (initialChecker)

private def unpackDigit (digit : WordNetwork.Word) : Complexity.Symbol :=
  WordNetwork.symbolOfCode ⟨digit.val % 4, Nat.mod_lt _ (by decide)⟩

def fullTerminal : Complexity.Tape :=
  ⟨capturedK2.left.map unpackDigit, capturedK2.right.map unpackDigit⟩

def firstPosition : Result := .inr (packConfig (checkStart Roadmap45.R4SCopy.copyWord))
def lastPosition : Result := .inr ⟨2833, ⟨19, 64836180763765514976756372870174392984569472378788076562432145776416450178326689787495422639798496785753091978301574830974924235553308989185732419283035505418714276358442943774038⟩⟩

theorem stopSeen : stages (checker.states+1) pages [0] lastPosition =
    some (.inl (true, packTape fullTerminal)) := by decide +kernel

theorem stop : CheckedPath checker 1 lastPosition (.inl (true, packTape fullTerminal)) :=
  checkedStages checker pages rows [0] lastPosition _ stopSeen

theorem initial_unchanged : checkingTarget.initial Roadmap45.R4SCopy.copyWord = initialChecker := rfl

theorem full_terminal_unchanged : WordNetwork.encodeTape fullTerminal = capturedK2 := rfl

#print axioms stop
#print axioms full_terminal_unchanged

end Roadmap45.R4SCopy.K2Long
