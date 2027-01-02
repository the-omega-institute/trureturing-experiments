import FixedCutsV2
import CheckerPrefixFirstBlock
import PrefixFirstBlock

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ReportRoute
open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open P4PreparedEliminationRoot (Γ A root raw)
open IndexedWindow (positive resultWire witness)
open IndexedWindow.K2Witness (beforeLast endTape)
open IndexedWindow.L2 (LiveTrace)
open TypedSKExecutableAcceptance (checkingTarget normalizingTarget)
open RandomAccessTape (IndexedAdvances)
open NormalPathWitness (tailState0 tailWindow0 finalTape)
open CheckerPrefix (snap256)
open NormalPrefixFirstBlock (s256)

/-- Only the two interior intervals remain to be supplied. The real loader,
the first block of each run and the terminal moves are already certified. -/
abbrev CheckerInterior := IndexedAdvances checkingTarget.program 133167
  snap256.state snap256.window 2815 beforeLast
abbrev NormalInterior := LiveTrace normalizingTarget.program 103232
  s256.state s256.window tailState0 tailWindow0

theorem positive_receipt (c : CheckerInterior) (n : NormalInterior) :
    positive.evaln (2^4096) 247804206491168184547999538510119737929423836 =
      some 101784873768827724566103926846891649754533044220884407358046577943169829336193873259426761569792830256902444464919827513782485987914384828075109844474534768259876477 ∧
    TypedSKProofWire.decode Γ A resultWire = some (root, witness) ∧
    TypedSKExecutableAcceptance.accept Γ root A witness = .ok () := by
  have checked := CheckerPrefix.fixed_trace_of_middle c
  have normal := NormalPathWitness.live_append NormalPrefixFirstBlock.first256 n
  have result := accepted_from_traces checked normal
  rw [fixed_request_identity.1, IndexedWindow.wire_number] at result
  rw [IndexedWindow.wire_number]
  exact result

#print axioms positive_receipt
end Roadmap45.ReportRoute
