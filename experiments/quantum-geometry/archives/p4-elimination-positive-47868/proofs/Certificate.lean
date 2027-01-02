import ConvertBound

set_option autoImplicit false
set_option exponentiation.threshold 4096
namespace D5.S0.Rewriting.P4Radix.LoadCheck
open D5.S0.Computability.WordNetwork
open TypedSKCodec (Bits)
open TypedSKValueCodec (bitCode)
open Lax51Proofs.RamToTM (bitsValue)
open ImportWord (word bit convert convert_value)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc comp pair
  dispatch dispatch_value sub sub_value from D5.S0.Rewriting.TypedSKRunCode
open private bitsValue_bound from D5.S0.Rewriting.TypedSKValueCodec
open private load paint from FastLoad

private theorem capG (d : Nat) (hd : d ≤ 6) (g : Nat → Nat) (hg : ∀ i, g i ≤ 1) :
    B 64 (Digits.block d g) := by
  apply grow (blockB d 1 _ (fun j => small (by decide) (hg j)))
  rw [one_mul]
  exact Nat.pow_le_pow_right (by decide) hd

theorem paintHit (d l : Nat) (hd : d ≤ 6) (hl : l ≤ 64) (g : Nat → Nat) (hg : ∀ i, g i ≤ 1) :
    Hit (2^4096) (paint d) (Nat.pair l (Digits.block d g)) := by
  let n := Nat.pair l (Digits.block d g)
  have nb : B 128 n := bound (b64 hl) (capG d hd g hg)
  have x : n < 2^4096 := grow nb (by decide)
  induction d generalizing l g with
  | zero =>
    apply dispatchHit (by decide) (grow nb (by decide)) (f x)
    · simp only [fst, n, Nat.unpair_pair]
      exact grow (b64 hl) (by decide)
    · intro _
      exact ⟨constHit x (by decide), b0 _⟩
    · intro _
      refine ⟨chain (s x) (i (subR x)), ?_⟩
      simp only [comp, inc, snd, n, Nat.unpair_pair, Digits.block]
      exact grow (b64 (by have := hg 0; omega)) (by decide)
  | succ d ih =>
    have h : d ≤ 6 := by omega
    have count : 2^d ≤ 64 := Nat.pow_le_pow_right (by decide) h
    have lower := both (f x) (left (s x) (subR x))
    have subH : Hit (2^4096) (sub fst (lit (2^d))) n :=
      subHit (by decide) (f x) (constHit x (by omega)) (by simpa [n, fst] using hl) count
    have higher := both subH (right (s x) (subR x))
    apply both (chain lower _) (chain higher _)
    · simp only [pair, comp, fst, snd, n, Nat.unpair_pair, Digits.block]
      exact ih l h hl g hg (bound (b64 hl) (capG d h g hg)) (grow (bound (b64 hl) (capG d h g hg)) (by decide : 128 ≤ 4096))
    · simp only [pair, comp, fst, snd, n, Nat.unpair_pair, Digits.block, sub_value, lit]
      have x' := bound (b64 (show l - 2^d ≤ 64 from (Nat.sub_le l _).trans hl)) (capG d h (fun j => g (2^d+j)) (fun j => hg _))
      exact ih (l-2^d) h ((Nat.sub_le l _).trans hl) _ (fun j => hg _) x' (grow x' (by decide : 128 ≤ 4096))

/-- The actual finite evaluator, not just the partial-function interpretation. -/
theorem bounded_loader (bs : Bits) (h : bs.length ≤ 64) :
    (ImportWord.loader 6).evaln (2^4096) (bitCode bs) = some (Six.start 6 (initial Six.table bs)) := by
  let n := bitCode bs
  have payload : bitsValue bs < ImportWord.limit 6 :=
    (bitsValue_bound bs).trans_le (Nat.pow_le_pow_right (by decide) h)
  have b : B 64 (bitsValue bs) := payload
  have x : n < 2^4096 := grow (bound (b64 h) b) (by decide : 128 ≤ 4096)
  have convertH : Hit (2^4096) (comp (convert 6) snd) n := by
    apply chain (s x)
    simp only [snd, n, bitCode, Nat.unpair_pair]
    exact convertHit _ _ le_rfl payload
  have painted : Hit (2^4096) (paint 6) (Scalar.value (pair fst (comp (convert 6) snd)) n) := by
    simp only [pair, comp, fst, snd, n, bitCode, Nat.unpair_pair, convert_value _ _ payload, word]
    exact paintHit 6 _ le_rfl h _ (fun i => by unfold bit; omega)
  have compiled : Hit (2^4096) (load 6) n :=
    both (constHit x (by decide)) (both (f x) (chain (both (f x) convertH) painted))
  have value : Scalar.value (load 6) n = Six.start 6 (initial Six.table bs) := by
    have eq := ImportWord.loader_exact 6 bs h
    rw [ImportWord.loader, Scalar.correct, Part.some_inj] at eq
    simpa only [n] using eq
  rw [← value]
  simpa only [ImportWord.loader, Hit, n] using compiled

theorem original_pair :
    (ImportWord.loader 6).evaln (2^4096) (bitCode hyp) = some (Six.start 6 (initial Six.table hyp)) ∧
    (ImportWord.loader 6).evaln (2^4096) (bitCode closed) = some (Six.start 6 (initial Six.table closed)) :=
  ⟨bounded_loader hyp (by decide), bounded_loader closed (by decide)⟩

#print axioms bounded_loader
#print axioms original_pair
end D5.S0.Rewriting.P4Radix.LoadCheck
