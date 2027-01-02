import PrefixAnchor
import PrefixLive00
import PrefixLive01
import PrefixLive02
import PrefixLive03
import PrefixLive04
import PrefixLive05
import PrefixLive06
import PrefixLive07

set_option autoImplicit false

namespace Roadmap45.NormalPrefixFirstBlock

open D5.S0.Computability.WordNetwork (Tape)
open D5.S0.Rewriting.TypedSKExecutableAcceptance (normalizingTarget)
open Roadmap45.IndexedWindow.L2 (fixture initialWindow LiveTrace)
open Roadmap45.NormalPathWitness (live_append)

theorem first256 :
    LiveTrace normalizingTarget.program 256 (normalizingTarget.initial fixture).state
      (initialWindow fixture) s256.state s256.window := by
  rw [start_state, start_window]
  exact live_append
    (live_append (live_append block000 block032) (live_append block064 block096))
    (live_append (live_append block128 block160) (live_append block192 block224))

theorem implicit_blank_becomes_explicit :
    s167.tape.update 0 .left ≠ (⟨s168.tape.left, [3]⟩ : Tape) := by
  intro equal
  have length := congrArg (fun t : Tape => t.right.length) equal
  change (2 : Nat) = 1 at length
  contradiction

#print axioms implicit_blank_becomes_explicit
#print axioms first256
end Roadmap45.NormalPrefixFirstBlock
