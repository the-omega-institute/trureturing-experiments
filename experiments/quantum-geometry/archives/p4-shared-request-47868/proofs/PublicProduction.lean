import SearchTotal

set_option autoImplicit false

namespace Roadmap45.Discovery.PublicProduction

open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSK (Ty)
open TypedSKProofEvidence (extract extract_iff_search)
open TypedSKGoalCodec (encode)
open TypedSKSixStateAcceptance (Request initial table pack unpack request_exact)
open TypedSKProofWireBounds (request)
open BiTagSixStateUniversal (initialConfig readValue word_halt_value)
open AxisTapeUniversal (runLane run_lane_eq_run)

/-- Reference value for the already defined object program on accepted goal encodings. -/
def wireOfExtract (Γ : List Ty) (a : Ty) : Nat :=
  match extract Γ a with
  | some (t, e) => TypedSKProofWire.encode Γ a t e
  | none => 0

theorem eval_extract (Γ : List Ty) (a : Ty) :
    positive.eval (encode Γ a) = Part.some (wireOfExtract Γ a) := by
  cases h : extract Γ a with
  | none =>
    have no : TypedSKProofSearch.search Γ a = false := by
      cases hs : TypedSKProofSearch.search Γ a with
      | false => rfl
      | true =>
        obtain ⟨output, found⟩ := (extract_iff_search Γ a).mpr hs
        rw [h] at found
        cases found
    simpa only [wireOfExtract, h] using search_absent Γ a no
  | some output =>
    obtain ⟨t, e⟩ := output
    simpa only [wireOfExtract, h] using exact_positive Γ a t e h

theorem decode_extract (Γ : List Ty) (a : Ty) :
    TypedSKProofWire.decode Γ a (wireOfExtract Γ a) = extract Γ a := by
  cases h : extract Γ a with
  | none =>
    have nz : encode Γ a ≠ 0 := by
      intro zero
      have valid := (TypedSKGoalCodec.decode_exact (encode Γ a) Γ a).mpr rfl
      rw [zero, show TypedSKGoalCodec.decode 0 = none by decide] at valid
      cases valid
    simp [wireOfExtract, h, TypedSKProofWire.decode, nz.symm]
  | some output =>
    obtain ⟨t, e⟩ := output
    simpa only [wireOfExtract, h] using
      (TypedSKProofWire.decode_exact Γ a _ t e).mpr rfl

/-- Every actual table return on a canonically decoded request has this exact
readout, including the missing-positive sentinel. -/
theorem returned_extract {raw : Nat} (Γ : List Ty) (a : Ty)
    (decoded : TypedSKGoalCodec.decode raw = some (Γ, a))
    (fuel : Nat) (answer : Bool) (out : Tape)
    (halt : run table fuel (initialConfig positive raw) = some (.inr (answer, out))) :
    answer = true ∧ readValue out = some (wireOfExtract Γ a) ∧
      (originalRead Γ a out).bind unpack = (extract Γ a).map (request Γ a) := by
  obtain ⟨trueAnswer, value, seen, actual, _⟩ :=
    (word_halt_value positive raw).1 fuel answer out (.inl halt)
  rw [(TypedSKGoalCodec.decode_exact raw Γ a).mp decoded, eval_extract] at actual
  have equal : value = wireOfExtract Γ a := Part.mem_some_iff.mp actual
  subst value
  have original : TypedSKGoalCodec.decode (encode Γ a) = some (Γ,a) :=
    (TypedSKGoalCodec.decode_exact _ _ _).mpr rfl
  refine ⟨trueAnswer, seen, ?_⟩
  rw [originalRead, seen, Option.bind_some, original, Option.bind_some, decode_extract]
  cases extract Γ a with
  | none => rfl
  | some payload =>
    simp only [Option.map_some, Option.bind_some]
    exact (request_exact _ _).mpr rfl

/-- On one fixed program and input, the all-budget profile pins both the
first stopping time and the complete tape; output equality alone cannot do it. -/
theorem profile_unique (p : Nat.Partrec.Code) (raw w1 w2 : Nat) (s1 s2 : Tape)
    (h1 : fullRun p raw w1 s1) (h2 : fullRun p raw w2 s2) :
    w1 = w2 ∧ s1 = s2 := by
  have le (m n : Nat) (s t : Tape) (first : fullRun p raw m s) (other : fullRun p raw n t) :
      n ≤ m := by
    have f := (first (m+1)).1
    have g := (other (m+1)).1
    rw [ite_eq_left (Nat.lt_succ_self _)] at f
    rw [f] at g
    by_cases enough : n < m+1
    · omega
    · rw [ite_eq_right enough] at g
      cases g
  have same : w1 = w2 := Nat.le_antisymm (le _ _ _ _ h2 h1) (le _ _ _ _ h1 h2)
  subst w2
  have f := (h1 (w1+1)).1
  have g := (h2 (w1+1)).1
  rw [ite_eq_left (Nat.lt_succ_self _)] at f g
  rw [f] at g
  exact ⟨rfl, congrArg Prod.snd (Sum.inr.inj (Option.some.inj g))⟩

theorem search_extract (Γ : List Ty) (a : Ty) :
    ∃ w s, fullRun positive (encode Γ a) w s ∧
      readValue s = some (wireOfExtract Γ a) ∧
      (originalRead Γ a s).bind unpack = (extract Γ a).map (request Γ a) ∧
      ∀ w' s', fullRun positive (encode Γ a) w' s' → w' = w ∧ s' = s := by
  obtain ⟨_, w, s, profile, _⟩ := total_search Γ a
  have halt := (profile (w+1)).1
  rw [ite_eq_left (Nat.lt_succ_self _)] at halt
  obtain ⟨_, read, linked⟩ := returned_extract Γ a
    ((TypedSKGoalCodec.decode_exact _ _ _).mpr rfl) (w+1) true s halt
  exact ⟨w, s, profile, read, linked, fun w' s' h => profile_unique _ _ w' w s' s h profile⟩

/-- The N3 consumer can initialize the actual aligned lane from the public
request configuration, using the public tape projection. -/
theorem verifier_lane (r : Request) (fuel : Nat) :
    runLane fuel (AxisTapeFeedback.initialLane 0 (initial r).tape) =
      run table fuel (initial r) := by
  have valid : (initial r).Valid 6 := by
    exact encode_config_valid biTagReference (by decide)
      (BiTagInput.load (BiTagUniversalReduction.translate
        (TypedSKSixStateAcceptance.programWithEvaluator
          (TypedSKRunCode.compile TypedSKExecutableAcceptance.normalizingTarget)) (pack r)))
  exact run_lane_eq_run fuel _ _ valid ⟨0, rfl, rfl⟩

private def A : Ty := .atom 0

example : wireOfExtract [] A = 0 := by
  have absent : TypedSKProofSearch.search [] A = false := by decide
  cases h : extract [] A with
  | none => rfl
  | some payload =>
    have yes := (extract_iff_search [] A).mp ⟨payload,h⟩
    rw [absent] at yes
    cases yes

example : ∃ t e, extract [] (.arr A A) = some (t,e) ∧
    wireOfExtract [] (.arr A A) = TypedSKProofWire.encode [] (.arr A A) t e := by
  obtain ⟨⟨t,e⟩, h⟩ := (extract_iff_search [] (.arr A A)).mpr (by decide)
  exact ⟨t,e,h,by simp only [wireOfExtract, h]⟩

#print axioms eval_extract
#print axioms returned_extract
#print axioms search_extract
#print axioms verifier_lane

end Roadmap45.Discovery.PublicProduction
