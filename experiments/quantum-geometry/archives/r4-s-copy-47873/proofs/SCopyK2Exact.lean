import SCopyChain0
import SCopyChain1
import SCopyChain2
import SCopyChain3
import SCopyChain4
import SCopyChain5
import SCopyChain6
import SCopyChain7
import SCopyChain8
import SCopyChain9
import SCopyChain10
import SCopyChain11
import SCopyChain12
import SCopyChain13
import SCopyChain14
import SCopyChain15
import SCopyChain16
import SCopyChain17
import SCopyChain18
import SCopyChain19
import SCopyChain20
import SCopyChain21
import SCopyChain22
import SCopyChain23
import SCopyChain24
import SCopyChain25
import SCopyChain26
import SCopyChain27
import SCopyChain28
import SCopyChain29
import SCopyChain30
import SCopyChain31
import SCopyChain32

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.R4SCopy.K2Long
open Roadmap45.PackedReplay
open Roadmap45.IdentityCertificate (checker)

open D5.S0.Computability
open D5.S0.Rewriting.TypedSKExecutableAcceptance (checkingTarget)
open Roadmap45.IdentityCertificate (checkStart)
open Roadmap45.R4SCopy.K2Capture (capturedK2)
open Roadmap45.R4SCopy.Request (initialChecker)

theorem prefixPath : CheckedPath checker 1059361 firstPosition lastPosition := by
  have checked0 := span0
  have checked1 := CheckedPath.join checked0 span1
  have checked2 := CheckedPath.join checked1 span2
  have checked3 := CheckedPath.join checked2 span3
  have checked4 := CheckedPath.join checked3 span4
  have checked5 := CheckedPath.join checked4 span5
  have checked6 := CheckedPath.join checked5 span6
  have checked7 := CheckedPath.join checked6 span7
  have checked8 := CheckedPath.join checked7 span8
  have checked9 := CheckedPath.join checked8 span9
  have checked10 := CheckedPath.join checked9 span10
  have checked11 := CheckedPath.join checked10 span11
  have checked12 := CheckedPath.join checked11 span12
  have checked13 := CheckedPath.join checked12 span13
  have checked14 := CheckedPath.join checked13 span14
  have checked15 := CheckedPath.join checked14 span15
  have checked16 := CheckedPath.join checked15 span16
  have checked17 := CheckedPath.join checked16 span17
  have checked18 := CheckedPath.join checked17 span18
  have checked19 := CheckedPath.join checked18 span19
  have checked20 := CheckedPath.join checked19 span20
  have checked21 := CheckedPath.join checked20 span21
  have checked22 := CheckedPath.join checked21 span22
  have checked23 := CheckedPath.join checked22 span23
  have checked24 := CheckedPath.join checked23 span24
  have checked25 := CheckedPath.join checked24 span25
  have checked26 := CheckedPath.join checked25 span26
  have checked27 := CheckedPath.join checked26 span27
  have checked28 := CheckedPath.join checked27 span28
  have checked29 := CheckedPath.join checked28 span29
  have checked30 := CheckedPath.join checked29 span30
  have checked31 := CheckedPath.join checked30 span31
  have checked32 := CheckedPath.join checked31 span32
  exact checked32

theorem source_short :
    Complexity.run checker 1059361 (checkStart Roadmap45.R4SCopy.copyWord) = none :=
  CheckedPath.continues prefixPath

theorem source_stop :
    Complexity.run checker 1059362 (checkStart Roadmap45.R4SCopy.copyWord) =
      some (true, fullTerminal) := by
  have completed := CheckedPath.join prefixPath stop
  have halted := CheckedPath.halts (start := checkStart Roadmap45.R4SCopy.copyWord) completed
  exact halted

theorem checking_all_budgets (fuel : Nat) :
    WordNetwork.run checkingTarget.program fuel initialChecker =
      if fuel < 1059362 then none else some (.inr (true, capturedK2)) := by
  rw [← initial_unchanged, check_physical]
  rw [source_profile checker _ 1059361 _ source_short source_stop]
  split
  · rfl
  · change some (Sum.inr (true, WordNetwork.encodeTape fullTerminal)) = _
    rw [full_terminal_unchanged]

#print axioms source_short
#print axioms source_stop
#print axioms checking_all_budgets

end Roadmap45.R4SCopy.K2Long
