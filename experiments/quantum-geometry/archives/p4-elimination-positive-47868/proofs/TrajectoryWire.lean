import FixedSemantic
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting
open D5.S0.Rewriting.P4Radix
open TypedSKExecutableAcceptance (checkingTarget normalizingTarget)
open P4PreparedEliminationRoot (raw A)
open TypedSKCodec (encodeResult)
open RandomAccessTape (Window)
open LoadedCap (bits)
open L2 (fixture LiveTrace)
open Nat.Partrec (Code)
open private Scalar.correct Scalar.code comp_eval pair_eval from D5.S0.Rewriting.TypedSKRunCode
open private constant constant_value from SharedROM
open private follows_states from ReplayCapInduction
open private Roadmap45.IndexedWindow.L2.initial_facts from L2Replay

/-- The two source paths certify the fixed example. No extra request fields
are used by the Code. The fields below are proof hypotheses, not data loaded
into the two replay programs. -/
structure CheckerPath (q : Nat → Word) (w : Nat → Window) : Prop where
  startQ : q 0 = (checkingTarget.initial bits).state
  startW : w 0 = initialWindow bits
  moves : ∀ i < 133424, RandomAccessTape.tick checkingTarget.program (q i) (w i) =
      .next (q (i+1)) (w (i+1))
  halt : RandomAccessTape.tick checkingTarget.program (q 133424) (w 133424) =
      .halt true (w 133424)
  present : 5 < (w 133424).rightLen
  symbols : ∀ j : Fin (encodeResult (.accepted A)).length,
      (w 133424).read ((w 133424).pos+j.val) = bitWord (encodeResult (.accepted A))[j.val]
  delimiter : (w 133424).read ((w 133424).pos+5) = 3

structure NormalPath (last : Word) (final : Window) : Prop where
  moves : LiveTrace normalizingTarget.program 103492
      (normalizingTarget.initial fixture).state (L2.initialWindow fixture) last final
  halt : RandomAccessTape.IndexedProgram.tick normalizingTarget.program last final = .halt true final
  present : 50 < final.rightLen
  symbols : ∀ i < 50, (final.read (final.pos+i)).val =
      Digits.digit (initial Six.table bits).tape.right i
  delimiter : final.read (final.pos+50) = 3

theorem checked {q : Nat → Word} {w : Nat → Window} (c : CheckerPath q w) :
    checkOnly.evaln GuardBounds.cap GuardBounds.subject = some GuardBounds.checkReceipt := by
  have result := Bounded.k2_numeric_halt 133424 q w true (by decide)
    c.startQ c.startW c.moves c.halt
  have live := follows_states checkingTarget.program 133424 q w c.moves
  rw [c.startQ, c.startW] at live
  have length : bits.length ≤ 64 := by decide +kernel
  obtain ⟨inv,size⟩ := initial_valid _ length
  obtain ⟨_,inv',size'⟩ := advance_exact live inv size
  have observed := Bounded.observationAtCap (w 133424) inv' size'
    (alphabet_trace live (alphabet_start bits)) true (encodeResult (.accepted A))
    (by decide +kernel) c.present c.symbols c.delimiter
  rw [reported_number.1] at observed
  exact checkOnly_exact result.2.2.2 observed

theorem terminal_facts {last : Word} {final : Window} (l : NormalPath last final) :
    final.Invariant ∧ final.cells.size = 256 ∧ Alphabet final := by
  obtain ⟨inv,size,_⟩ := Roadmap45.IndexedWindow.L2.initial_facts fixture (by decide +kernel)
  obtain ⟨_,windows,_,_,_,endW,valid,_⟩ :=
    L2.trace_positions l.moves inv size (L2.initial_alphabet fixture)
  rw [← endW]
  exact valid 103492 le_rfl

theorem normalized {last : Word} {final : Window} (l : NormalPath last final) :
    NormalReadout.normalReceipt.eval GuardBounds.subject = Part.some GuardBounds.normReceipt := by
  have endValue := NormalReadout.endpoint_exact l.moves l.halt
  have member : frame 5 0 final ∈ NormalReadout.endpoint.eval LoadedCap.subject :=
    Code.evaln_sound endValue
  have finish := Part.eq_some_iff.mpr member
  obtain ⟨inv,size,_⟩ := terminal_facts l
  have output := NormalReadout.identity_result bits final inv size (by decide +kernel)
    l.present l.symbols l.delimiter
  rw [← subject_matches, NormalReadout.normalReceipt, pair_eval, Scalar.correct, constant_value,
    comp_eval, pair_eval, Code.eval_id, finish]
  simp only [Part.bind_some, Part.map_some]
  change Part.map (Nat.pair 103493) ((NormalReadout.output bits.length).eval
    (Nat.pair (TypedSKValueCodec.bitCode bits) (frame 5 0 final))) = _
  rw [output, Part.map_some]
  exact congrArg Part.some (congrArg (Nat.pair 103493) (congrArg (Nat.pair 5) subject_matches))

/-- The numerical program returns the original proof wire on the two paths.
The existential fuel is intentionally separate from the fixed cap claim. -/
theorem from_paths {q : Nat → Word} {w : Nat → Window} {last : Word} {final : Window}
    (c : CheckerPath q w) (l : NormalPath last final) :
    positive.eval raw = Part.some resultWire ∧ ∃ k, positive.evaln k raw = some resultWire := by
  have ck : checkOnly.eval GuardBounds.subject = Part.some GuardBounds.checkReceipt :=
    Part.eq_some_iff.mpr (Code.evaln_sound (checked c))
  have both : bothReceipts.eval GuardBounds.subject = Part.some GuardBounds.replayReceipt := by
    rw [bothReceipts, pair_eval, ck, normalized l, Part.bind_some, Part.map_some]
    rfl
  have result := actual_positive both
  refine ⟨result, ?_⟩
  have found : resultWire ∈ positive.eval raw := Part.eq_some_iff.mp result
  exact Code.evaln_complete.mp found

#print axioms checked
#print axioms terminal_facts
#print axioms normalized
#print axioms from_paths
end Roadmap45.IndexedWindow
