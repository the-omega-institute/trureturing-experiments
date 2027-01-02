import ReadoutParser

set_option autoImplicit false

namespace Roadmap45.ReadoutWork
open D5.S0.Computability.WordNetwork
open private blocks isBlank from D5.S0.Computability.WordNetwork.BiTagTerminalReadout

-- A recursive step consumes a symbol and adds at most one letter.
-- The closing delimiter returns the existing accumulator.
private theorem blocks_length (q h : Nat) (symbols : List Complexity.Symbol)
    (n : Nat) (acc : List (Fin q)) :
    ∀ ys, blocks q h symbols n acc = some ys →
      ys.length ≤ acc.length + symbols.length := by
  fun_induction blocks q h symbols n acc <;>
    simp_all (config := { zetaDelta := true })
  case case2 rest n acc ih =>
    intro ys parsed
    have bound := ih ys parsed
    omega
  case case6 rest n acc a notDouble read ih =>
    intro ys parsed
    have bound := ih ys parsed
    omega

/-- A successful word-level terminal readout returns at most one letter per
original right-hand tape cell. -/
theorem decodeWords_length_le (q h : Nat) (t : Tape) (tag : Fin h)
    (letters : List (Fin q))
    (success : BiTagTerminalReadout.decodeWords q h t = some (tag, letters)) :
    letters.length ≤ t.right.length := by
  unfold BiTagTerminalReadout.decodeWords at success
  obtain ⟨decoded, decoded_ok, parsed_ok⟩ := Option.bind_eq_some_iff.mp success
  have length_eq := (tapePass_success t decoded decoded_ok).2
  have trimmed_le : (decoded.right.reverse.dropWhile isBlank).length ≤
      decoded.right.length := by
    simpa only [List.length_reverse] using
      (List.dropWhile_sublist (l := decoded.right.reverse) isBlank).length_le
  unfold BiTagTerminalReadout.decode at parsed_ok
  split at parsed_ok
  · split at parsed_ok
    · rename_i rest shape
      obtain ⟨found, payload_ok, pair_ok⟩ := Option.map_eq_some_iff.mp parsed_ok
      have same : found = letters := congrArg Prod.snd pair_ok
      subst found
      have bound := blocks_length q h rest 0 [] letters payload_ok
      rw [shape] at trimmed_le
      simp only [List.length_cons] at trimmed_le
      simp only [List.length_nil, Nat.zero_add] at bound
      omega
    · simp at parsed_ok
  · simp at parsed_ok

#print axioms decodeWords_length_le

end Roadmap45.ReadoutWork
