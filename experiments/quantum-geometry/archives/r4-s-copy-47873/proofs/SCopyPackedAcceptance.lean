import SCopyPairChecked
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false

namespace Roadmap45.R4SCopy.PairChecked

open D5.S0.Rewriting.TypedSKExecutableAcceptance (accept)
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance (Request pack unpack)
open Roadmap45.R4SCopy.Request (request)
open Roadmap45.R4SCopy.K2Capture (frozenRaw n2_contents)
open private fixedProgram fixed_eval failureCode from
  D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance

private theorem packed_of_acceptance (r : Request)
    (checked : accept r.context r.subject r.declared r.evidence = .ok ()) :
    fixedProgram.eval (pack r) = Part.some 0 := by
  have computed := fixed_eval r.context r.subject r.declared r.evidence
  change fixedProgram.eval (pack r) =
    Part.some (failureCode (accept r.context r.subject r.declared r.evidence)) at computed
  exact computed.trans (congrArg (fun result => Part.some (failureCode result)) checked)

theorem exact_original_number :
    frozenRaw.size = 1160 ∧ unpack frozenRaw = some request ∧
      fixedProgram.eval frozenRaw = Part.some 0 := by
  have atPack := packed_of_acceptance request accepted_exact
  exact ⟨n2_contents.2.1,n2_contents.2.2,
    (congrArg (fun n => fixedProgram.eval n) n2_contents.1).trans atPack⟩

#print axioms exact_original_number

end Roadmap45.R4SCopy.PairChecked
