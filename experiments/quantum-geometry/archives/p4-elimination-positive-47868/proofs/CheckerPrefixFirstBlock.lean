import CheckerPrefixBlock96

set_option autoImplicit false

namespace Roadmap45.CheckerPrefix

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSKExecutableAcceptance (checkingTarget)
open RandomAccessTape (Window IndexedAdvances)
open Roadmap45.IndexedWindow (initialWindow)
open Roadmap45.IndexedWindow.K2Witness (FixedTrace lastQ finish beforeLast lastMove)
open Roadmap45.LoadedCap (bits)

/-- The first 256 continue transitions from the original K2 loader. -/
theorem first256 :
    IndexedAdvances checkingTarget.program 256 (checkingTarget.initial bits).state
      (initialWindow bits) snap256.state snap256.window :=
  append (append initialTo32 block32to96) block96to256

theorem endpoint256 :
    snap256.state = 39 ∧ snap256.window.pos = 134 ∧ snap256.window.cells.size = 256 ∧
      snap256.window.toTape = snap256.tape := by
  refine ⟨rfl, rfl, ?_, Window.place_exact _ _ _ (by decide +kernel) (by decide +kernel)⟩
  simp [Snapshot.window, Window.place]

/-- The remaining live block ends at the original pre-final checkpoint.
The existing last move closes the same FixedTrace consumed by checkerPath. -/
theorem fixed_trace_of_middle
    (middle : IndexedAdvances checkingTarget.program 133167
      snap256.state snap256.window 2815 beforeLast) : FixedTrace :=
  append first256 (append middle (.more lastMove (.zero lastQ finish)))

#print axioms first256
#print axioms endpoint256
#print axioms fixed_trace_of_middle
end Roadmap45.CheckerPrefix
