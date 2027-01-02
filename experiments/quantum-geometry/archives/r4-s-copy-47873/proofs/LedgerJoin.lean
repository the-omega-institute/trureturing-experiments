import LedgerGroup0
import LedgerGroup1
import LedgerGroup2
import LedgerGroup3
import LedgerGroup4
import LedgerGroup5
import LedgerGroup6
import LedgerGroup7
import LedgerGroup8
import LedgerGroup9
import LedgerGroup10
import LedgerGroup11
import LedgerGroup12
import LedgerGroup13
import LedgerGroup14
import LedgerGroup15
import LedgerGroup16
import LedgerGroup17
import LedgerGroup18
import LedgerGroup19
import LedgerGroup20
import LedgerEndpoint

set_option autoImplicit false
set_option linter.defProp false

namespace Roadmap45.SCopyMovement

open D5.S0.Computability
open D5.S0.Rewriting.TypedSKExecutableAcceptance (normalizingTarget)

theorem all_transfers : Certified p0 p105 := by
  have push : PushRule := push_home
  have p5_ok := group0 push
  have p10_ok := p5_ok.join (group1 push)
  have p15_ok := p10_ok.join (group2 push)
  have p20_ok := p15_ok.join (group3 push)
  have p25_ok := p20_ok.join (group4 push)
  have p30_ok := p25_ok.join (group5 push)
  have p35_ok := p30_ok.join (group6 push)
  have p40_ok := p35_ok.join (group7 push)
  have p45_ok := p40_ok.join (group8 push)
  have p50_ok := p45_ok.join (group9 push)
  have p55_ok := p50_ok.join (group10 push)
  have p60_ok := p55_ok.join (group11 push)
  have p65_ok := p60_ok.join (group12 push)
  have p70_ok := p65_ok.join (group13 push)
  have p75_ok := p70_ok.join (group14 push)
  have p80_ok := p75_ok.join (group15 push)
  have p85_ok := p80_ok.join (group16 push)
  have p90_ok := p85_ok.join (group17 push)
  have p95_ok := p90_ok.join (group18 push)
  have p100_ok := p95_ok.join (group19 push)
  have p105_ok := p100_ok.join (group20 push)
  exact p105_ok

theorem s_copy_exact (fuel : Nat) :
    WordNetwork.run normalizingTarget.program fuel (normalizingTarget.initial copyWord) =
      if fuel < 5931550 then none else some (.inr (true,captured)) :=
  full_word all_transfers fuel

def s_copy_resources := resource_profile all_transfers

#print axioms all_transfers
#print axioms s_copy_exact
#print axioms s_copy_resources

end Roadmap45.SCopyMovement
