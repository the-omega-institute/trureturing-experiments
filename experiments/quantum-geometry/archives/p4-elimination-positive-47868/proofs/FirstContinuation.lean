import Block256To512

set_option autoImplicit false

namespace Roadmap45.NormalFullContinuation

open D5.S0.Rewriting.TypedSKExecutableAcceptance (normalizingTarget)
open Roadmap45.IndexedWindow.L2 (LiveTrace fixture initialWindow)
open Roadmap45.NormalPathWitness (live_append)
open Roadmap45.NormalPrefixFirstBlock (s256 first256)

theorem continuation256To512 :
    LiveTrace normalizingTarget.program 256 s256.state s256.window
      at512.source.state at512.source.window := block256To512

theorem actualPrefix512 :
    LiveTrace normalizingTarget.program 512 (normalizingTarget.initial fixture).state
      (initialWindow fixture) at512.source.state at512.source.window :=
  live_append first256 continuation256To512

#print axioms continuation256To512
#print axioms actualPrefix512
end Roadmap45.NormalFullContinuation
