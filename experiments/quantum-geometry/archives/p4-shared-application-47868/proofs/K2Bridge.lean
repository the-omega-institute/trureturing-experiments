import K2Terminal
import IndexedWindow
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.K2Witness
open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open TypedSKExecutableAcceptance (checkingTarget)
open Roadmap45.SharedApplicationP1 (A Γ root)
open TypedSKCodec (encodeResult encodeInput)
open RandomAccessTape (Window IndexedAdvances)
open LoadedCap (bits)
open private read_place from WindowLoad

/-- Only the live moves are outstanding. The final scan is proved separately. -/
abbrev FixedTrace :=
  IndexedAdvances checkingTarget.program 133424 (checkingTarget.initial bits).state
    (initialWindow bits) lastQ finish


end Roadmap45.IndexedWindow.K2Witness
