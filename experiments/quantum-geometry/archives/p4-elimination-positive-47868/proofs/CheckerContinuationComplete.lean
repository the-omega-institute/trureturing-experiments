import CheckerContinuationTo133423

set_option autoImplicit false
set_option maxRecDepth 4096

namespace Roadmap45.CheckerContinuation

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSKExecutableAcceptance (checkingTarget)
open RandomAccessTape (IndexedAdvances)
open CheckerPrefix
open Roadmap45.IndexedWindow.K2Witness (FixedTrace beforeLast checkerPath lastQ finish)

theorem endState : snap133423.state = 2815 := rfl

theorem endWindow : snap133423.window = beforeLast := by
  change RandomAccessTape.Window.place snap133423.tape 256 127 =
    RandomAccessTape.Window.place ⟨[0], 3 :: Roadmap45.IndexedWindow.K2Witness.endTape.right⟩ 256 127
  have tape : snap133423.tape = ⟨[0], 3 :: Roadmap45.IndexedWindow.K2Witness.endTape.right⟩ := by
    rfl
  rw [tape]

theorem continuation :
    IndexedAdvances checkingTarget.program 133167 snap256.state snap256.window 2815 beforeLast := by
  rw [← endState, ← endWindow]
  exact through133423

theorem fullTrace : FixedTrace := fixed_trace_of_middle continuation

theorem fullCheckerPath :
    ∃ q w, Roadmap45.IndexedWindow.CheckerPath q w ∧ q 133424 = lastQ ∧ w 133424 = finish :=
  checkerPath fullTrace

#print axioms continuation
#print axioms fullTrace
#print axioms fullCheckerPath
end Roadmap45.CheckerContinuation
