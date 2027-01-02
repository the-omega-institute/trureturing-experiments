import EndpointJoin

set_option autoImplicit false
set_option maxRecDepth 8192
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


open TypedSKProofAcceptance (Evidence readRun)
open TypedSKCodec (encodeInput encodeResult)

theorem fixed_budgets (c : CheckerInterior) (n : NormalInterior) :
    (∀ k ≤ 133424, readRun checkingTarget k (encodeInput Γ root) = .error .fuel) ∧
    (∀ k ≤ 103492, readRun normalizingTarget k (encodeInput Γ root) = .error .fuel) := by
  have trace := CheckerPrefix.fixed_trace_of_middle c
  have before := NormalPathWitness.live_append NormalPrefixFirstBlock.first256 n
  have path := NormalPathWitness.normal_path_of_prefix before
  have first := (IndexedWindow.K2Witness.physical trace).1
  have second := (IndexedWindow.L2.original_halt (by decide +kernel : IndexedWindow.L2.fixture.length ≤ 58)
    path.moves true path.halt).1
  constructor
  · intro k hk
    rw [← IndexedWindow.K2Witness.seed.1, readRun, first k hk]
    rfl
  · intro k hk
    rw [← show IndexedWindow.L2.fixture = encodeInput Γ root by decide +kernel, readRun, second k hk]
    rfl

private theorem reject_cases {k l : Nat} (u : TypedSKProofAcceptance.Target k)
    (v : TypedSKProofAcceptance.Target l) (ctx : List TypedSK.Ty) (t m : TypedSK.Term)
    (a b : TypedSK.Ty) (k0 l0 : Nat)
    (c0 : readRun u k0 (encodeInput ctx t) = .error .fuel)
    (n0 : readRun v l0 (encodeInput ctx t) = .error .fuel)
    (c1 : readRun u (k0+1) (encodeInput ctx t) = .ok (true,encodeResult (.accepted a)))
    (n1 : readRun v (l0+1) (encodeInput ctx t) = .ok (true,encodeInput ctx t))
    (diff : encodeResult (.accepted a) ≠ encodeResult (.accepted b))
    (norm : encodeInput ctx t ≠ encodeInput ctx m) :
    TypedSKProofAcceptance.accept u v ctx t a ⟨k0,l0+1,t⟩ = .error (.checkRun .fuel) ∧
    TypedSKProofAcceptance.accept u v ctx t a ⟨k0+1,l0,t⟩ = .error (.evaluationRun .fuel) ∧
    TypedSKProofAcceptance.accept u v ctx t b ⟨k0+1,l0+1,t⟩ = .error .typeResultMismatch ∧
    TypedSKProofAcceptance.accept u v ctx t a ⟨k0+1,l0+1,m⟩ = .error .normalFormMismatch := by
  simp only [TypedSKProofAcceptance.accept, c0, n0, c1, n1, diff, norm, ite_false, ite_true, and_self]

theorem original_rejections (c : CheckerInterior) (n : NormalInterior) :
    TypedSKExecutableAcceptance.accept Γ root A ⟨133424,103493,root⟩ = .error (.checkRun .fuel) ∧
    TypedSKExecutableAcceptance.accept Γ root A ⟨133425,103492,root⟩ = .error (.evaluationRun .fuel) ∧
    TypedSKExecutableAcceptance.accept Γ root (.atom 1) witness = .error .typeResultMismatch ∧
    TypedSKExecutableAcceptance.accept Γ root A ⟨133425,103493,.var 0⟩ = .error .normalFormMismatch := by
  have bounds := fixed_budgets c n
  have ok := (TypedSKProofAcceptance.replay_iff checkingTarget normalizingTarget Γ root A witness).mp
    (positive_receipt c n).2.2
  change readRun checkingTarget 133425 (encodeInput Γ root) = .ok (true,encodeResult (.accepted A)) ∧
    readRun normalizingTarget 103493 (encodeInput Γ root) = .ok (true,encodeInput Γ root) at ok
  have diff : encodeResult (.accepted A) ≠ encodeResult (.accepted (.atom 1)) := by decide +kernel
  have norm : encodeInput Γ root ≠ encodeInput Γ (.var 0) := by decide +kernel
  exact reject_cases checkingTarget normalizingTarget Γ root (.var 0) A (.atom 1) 133424 103492
    (bounds.1 _ le_rfl) (bounds.2 _ le_rfl) ok.1 ok.2 diff norm

theorem original_binding : TypedSKProofWire.decode [] A resultWire = none ∧
    TypedSKProofWire.decode Γ (.atom 1) resultWire = none := by
  simp only [TypedSKProofWire.decode, resultWire, TypedSKProofWire.encode, Nat.unpair_pair]
  have ctx : TypedSKGoalCodec.encode Γ A ≠ TypedSKGoalCodec.encode [] A := by decide +kernel
  have ty : TypedSKGoalCodec.encode Γ A ≠ TypedSKGoalCodec.encode Γ (.atom 1) := by decide +kernel
  simp only [ctx, ty, false_and, ite_false, and_self]

#print axioms original_rejections
#print axioms original_binding
end Roadmap45.ReportRoute
