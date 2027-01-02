import PublicProduction
import BatchSummary
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false

namespace Roadmap45.SharedApplicationP1

open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open Roadmap45.Discovery (positive fullRun originalRead)
open Roadmap45.Discovery.Batch
open Roadmap45.Discovery.PublicProduction
open TypedSK (Ty Term)
open TypedSKProofAcceptance (Evidence Target readRun replay_iff)
open TypedSKProofEvidence (extract extract_valid)
open TypedSKExecutableAcceptance (accept checkingTarget normalizingTarget)
open TypedSKCodec (encodeInput)
open TypedSKSixStateAcceptance (Request initial observation pack unpack)
open TypedSKSixStateEquivalence (firstBudget)
open TypedSKProofWireBounds (request)
open BiTagSixStateUniversal (readValue)
open private unique from D5.S0.Rewriting.TypedSKTerminal

def A : Ty := .atom 0
def Γ : List Ty := [.arr A A, .arr (.arr A A) A]
def root : Term := .app (.var 1) (.var 0)
def witness : Evidence := ⟨133425, 103493, root⟩
def raw : Nat := 247804206491168184547999538510119737929423836
def wire : Nat := 101784873768827724566103926846891649754533044220884407358046577943169829336193873259426761569792830256902444464919827513782485987914384828075109844474534768259876477
def packed : Nat := 5735385418598192104312615959606564062303081925350751087601717431897811920440397168510771003836880905841112806404639746622153360864316245146077038249273503269158608392599681997089700916564880647699157579326890528772165156246651167987035166
def claim : Request := request Γ A (root, witness)

theorem goal_number : TypedSKGoalCodec.encode Γ A = raw := by decide +kernel
theorem wire_number : TypedSKProofWire.encode Γ A root witness = wire := by decide +kernel
theorem packed_number : pack claim = packed := by decide +kernel
theorem widths : raw.size = 148 ∧ wire.size = 545 ∧ packed.size = 790 := by decide +kernel
theorem term_exact : TypedSKProofEvidence.extractTerm Γ A = some root := rfl

theorem search_yes : TypedSKProofSearch.search Γ A = true :=
  (TypedSKProofEvidence.extractTerm_iff_search Γ A).mp ⟨root, term_exact⟩

/-- The original first successful L3 acceptance and the two minimality facts. -/
structure OldReceipt : Prop where
  accepted : accept Γ root A witness = .ok ()
  checker_early : ∀ k < witness.checkingFuel,
    readRun checkingTarget k (encodeInput Γ root) = .error .fuel
  normalizer_early : ∀ k < witness.evaluationFuel,
    readRun normalizingTarget k (encodeInput Γ root) = .error .fuel

private theorem fuel_unique {states : Nat} (target : Target states)
    (input : TypedSKCodec.Bits) (m n : Nat) (x y : Bool × TypedSKCodec.Bits)
    (atM : readRun target m input = .ok x) (atN : readRun target n input = .ok y)
    (earlyM : ∀ k < m, readRun target k input = .error .fuel)
    (earlyN : ∀ k < n, readRun target k input = .error .fuel) : m = n := by
  rcases Nat.lt_trichotomy m n with h | h | h
  · rw [earlyN m h] at atM
    cases atM
  · exact h
  · rw [earlyM n h] at atN
    cases atN

theorem extraction (old : OldReceipt) : extract Γ A = some (root, witness) := by
  obtain ⟨⟨term, evidence⟩, found⟩ :=
    (TypedSKProofEvidence.extract_iff_search Γ A).mpr search_yes
  have same : term = root :=
    Option.some.inj ((P4Positive.extracted_term Γ A term evidence found).symm.trans term_exact)
  subst term
  have accepted := extract_valid Γ A root evidence found
  have run := (replay_iff checkingTarget normalizingTarget Γ root A evidence).mp accepted.1
  have oldRun := (replay_iff checkingTarget normalizingTarget Γ root A witness).mp old.accepted
  have checker := fuel_unique _ _ _ _ _ _ run.1 oldRun.1 accepted.2.1 old.checker_early
  have normalizer := fuel_unique _ _ _ _ _ _ run.2 oldRun.2 accepted.2.2 old.normalizer_early
  have a := TypedSKExecutableAcceptance.accept_sound _ _ _ _ accepted.1
  have b := TypedSKExecutableAcceptance.accept_sound _ _ _ _ old.accepted
  obtain ⟨n, _, _, first, _⟩ := a.2.2.2
  obtain ⟨m, _, _, second, _⟩ := b.2.2.2
  have normal := unique first a.2.2.1 second b.2.2.1
  have evidence_exact : evidence = witness := by
    cases evidence
    unfold witness at checker normalizer normal ⊢
    exact Evidence.mk.injEq _ _ _ _ _ _ |>.mpr ⟨checker, normalizer, normal⟩
  exact evidence_exact ▸ found

theorem fixed_wire (old : OldReceipt) : wireOfExtract Γ A = wire := by
  rw [wireOfExtract, extraction old]
  exact wire_number

theorem fixed_request (old : OldReceipt) :
    (extract Γ A).map (request Γ A) = some claim := by
  rw [extraction old]
  rfl

#print axioms term_exact
#print axioms fixed_wire
#print axioms fixed_request

end Roadmap45.SharedApplicationP1
