import L2Bounds
import BoundedDigit
import LoadedCap

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.L2Input

open Nat.Partrec (Code)
open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.P4Radix
open D5.S0.Rewriting.P4Radix.LoadCheck
open D5.S0.Rewriting.TypedSKValueCodec (bitCode packInput)
open D5.S0.Rewriting.TypedSKExecutableAcceptance (normalizingTarget)
open Roadmap45.RandomAccessTape (Window normalizing_initial_layout)
open Roadmap45.IndexedWindow.Bounded (enough big fixed dataWidth writeHit)
open Roadmap45.IndexedTapeBlock (writeDigit)
open Roadmap45.LoadedCap (bits packed)
local notation "budget" => LoadedCap.cap
open Checker.Wide (evaln_comp_frame)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc comp pair comp_eval
  from D5.S0.Rewriting.TypedSKRunCode
open private slide slide_value from Digits
open private constant constant_value from SharedROM
open private payload prefixSeparator appendSeparator suffixSeparators homeBody asIndexed
  prefix_exact append_exact body_exact from L2IndexedInput
open private project_left project_right id_at pair_at from LoadedCap

private theorem limitCap : enough budget := by unfold enough LoadedCap.cap; decide +kernel

private theorem hitResult {k x y : Nat} {a : Scalar} (hit : Hit k a x)
    (meaning : (Scalar.code a).eval x = Part.some y) :
    (Scalar.code a).evaln k x = some y := by
  rw [Scalar.correct, Part.some_inj] at meaning
  rw [← meaning]
  exact hit

private theorem block128 (d : Nat) (hd : d ≤ 6) (g : Nat → Nat) (hg : ∀ j, g j < 4) :
    B 128 (Digits.block d g) := by
  have bound := blockB d 2 g (fun j => hg j)
  refine grow bound ?_
  have exponent : 2^d ≤ (64 : Nat) := Nat.pow_le_pow_right (by decide) hd
  omega

private theorem shifted256 (d : Nat) (hd : d ≤ 6) (w : Nat) (hw : w < 4)
    (g : Nat → Nat) (hg : ∀ j, g j < 4) :
    B 256 (Scalar.value (slide d) (Nat.pair w (Digits.block d g))) := by
  rw [slide_value]
  exact bound (block128 d hd _ (fun j => by cases j <;> first | exact hw | exact hg _))
    ((hg _).trans_le (by decide))

private theorem slideJoinHit {k x : Nat} (fit : x < k) :
    Hit k (pair (pair (comp fst fst) (comp fst snd)) (comp snd snd)) x :=
  both (both (left (f fit) (subL fit)) (left (s fit) (subR fit))) (right (s fit) (subR fit))

/-- The actual divide-and-conquer slide of Digits.push, including a carry
equal to the real separator. All intermediate pairs are below the budget. -/
theorem slideFourHit {k : Nat} (h : enough k) (d : Nat) (hd : d ≤ 6)
    (w : Nat) (hw : w < 4) (g : Nat → Nat) (hg : ∀ j, g j < 4) :
    Hit k (slide d) (Nat.pair w (Digits.block d g)) := by
  induction d generalizing w g with
  | zero =>
    have size : B 256 (Nat.pair w (Digits.block 0 g)) :=
      bound (hw.trans_le (by decide)) (block128 0 hd g hg)
    exact idHit (big h (grow size (by decide)))
  | succ d ih =>
    have depth : d ≤ 6 := by omega
    let g' := fun j => g (2^d+j)
    let a := Nat.pair w (Digits.block (d+1) g)
    let x := Nat.pair w (Digits.block d g)
    let lo := comp (slide d) (pair fst (comp fst snd))
    let hi := comp (slide d) (pair (comp snd fst) snd)
    let b := Nat.pair (Scalar.value (slide d) x) (Digits.block d g')
    have asize : B 256 a := bound (hw.trans_le (by decide)) (block128 _ hd g hg)
    have aFit : a < k := big h (grow asize (by decide))
    have low : Hit k lo a := by
      apply chain (both (f aFit) (left (s aFit) (subR aFit)))
      simp only [pair, fst, snd, comp, a, Nat.unpair_pair, Digits.block]
      exact ih depth w hw g hg
    have loVal : Scalar.value lo a = Scalar.value (slide d) x := by
      simp only [lo, a, x, comp, pair, fst, snd, Nat.unpair_pair, Digits.block]
    have loB : B 256 (Scalar.value (slide d) x) := shifted256 d depth w hw g hg
    have hiData : B 128 (Digits.block d g') := block128 d depth g' (fun j => hg _)
    have bFit : b < k := big h (grow (bound loB (grow hiData (by decide))) (by decide))
    have pre : Scalar.value (pair lo (comp snd snd)) a = b := by
      rw [show Scalar.value (pair lo (comp snd snd)) a =
        Nat.pair (Scalar.value lo a) (Scalar.value (comp snd snd) a) from rfl, loVal]
      simp only [b, a, comp, snd, Nat.unpair_pair, Digits.block, g']
    have hiVal : Scalar.value (pair (comp snd fst) snd) b =
        Nat.pair (g (2^d-1)) (Digits.block d g') := by
      simp only [pair, comp, fst, snd, b, x, Nat.unpair_pair, slide_value]
    have high : Hit k hi b := by
      apply chain (both (right (f bFit) (subL bFit)) (s bFit))
      rw [hiVal]
      exact ih depth _ (hg _) g' (fun j => hg _)
    have hiB : B 256 (Scalar.value hi b) := by
      change B 256 (Scalar.value (slide d) (Scalar.value (pair (comp snd fst) snd) b))
      rw [hiVal]
      exact shifted256 d depth _ (hg _) g' (fun j => hg _)
    apply chain (chain (both low (right (s aFit) (subR aFit))) (pre.symm ▸ both (f bFit) high))
    apply slideJoinHit
    change Scalar.value (pair fst hi) (Scalar.value (pair lo (comp snd snd)) a) < k
    rw [pre]
    simp only [pair, fst, b, Nat.unpair_pair]
    exact big h (grow (bound loB hiB) (by decide))


private theorem digitFour (xs : List Word) (valid : ∀ t ∈ xs, t.val < 4) (j : Nat) :
    Digits.digit xs j < 4 := by
  unfold Digits.digit
  by_cases present : j < xs.length
  · rw [List.getElem?_eq_getElem present, Option.getD_some]
    exact valid _ (List.getElem_mem present)
  · rw [List.getElem?_eq_none (by omega)]
    decide

private theorem side256 (xs : List Word) (room : xs.length ≤ 64)
    (valid : ∀ t ∈ xs, t.val < 4) : B 256 (Digits.pack 6 xs) :=
  bound (room.trans_lt (by decide)) (block128 6 le_rfl _ (digitFour xs valid))

attribute [local irreducible] slide

private theorem pushThree (d m : Nat) (hd : d ≤ 6) (hm : m ≤ 64)
    (g : Nat → Nat) (hg : ∀ j, g j < 4) :
    (Digits.push d).evaln budget (Nat.pair 3 (Nat.pair m (Digits.block d g))) =
      some (Nat.pair (m+1) (Digits.block d (Digits.place 3 g))) := by
  let D := Digits.block d g
  let x := Nat.pair 3 (Nat.pair m D)
  let put := pair (comp inc (comp fst snd))
    (comp fst (comp (slide d) (pair fst (comp snd snd))))
  have side : B 256 (Nat.pair m D) := bound (hm.trans_lt (by decide)) (block128 d hd g hg)
  have xSize : B 512 x := bound (p:=256) (by decide : (3 : Nat) < 2^256) side
  have xFit : x < budget := big limitCap (grow xSize (by decide))
  have header : Hit budget (comp fst snd) x := left (s xFit) (subR xFit)
  have headerVal : Scalar.value (comp fst snd) x = m := by
    simp only [x, comp, fst, snd, Nat.unpair_pair]
  have len : Hit budget (comp inc (comp fst snd)) x :=
    chain header (i (by rw [headerVal]; exact hm.trans_lt (by decide +kernel)))
  have args : Hit budget (pair fst (comp snd snd)) x := both (f xFit) (right (s xFit) (subR xFit))
  have argsVal : Scalar.value (pair fst (comp snd snd)) x = Nat.pair 3 D := by
    simp only [x, pair, comp, fst, snd, Nat.unpair_pair]
  have moved : Hit budget (comp (slide d) (pair fst (comp snd snd))) x :=
    chain args (argsVal.symm ▸ slideFourHit limitCap d hd 3 (by decide) _ hg)
  have movedFit : Scalar.value (comp (slide d) (pair fst (comp snd snd))) x < budget := by
    change Scalar.value (slide d) (Scalar.value (pair fst (comp snd snd)) x) < budget
    rw [argsVal]
    exact big limitCap (grow (shifted256 d hd 3 (by decide) _ hg) (by decide))
  have direct : Hit budget put x := both len (left moved movedFit)
  have pushShape : Digits.push d = Scalar.code put := rfl
  have value : Scalar.value put x = Nat.pair (m+1) (Digits.block d (Digits.place 3 g)) := by
    simp only [put, pair, comp, inc, fst, snd, x, D, Nat.unpair_pair, slide_value]
  rw [pushShape, ← value]
  exact direct

private theorem putFirst (xs : List Word) (room : xs.length ≤ 64)
    (valid : ∀ t ∈ xs, t.val < 4) :
    prefixSeparator.evaln budget (Digits.pack 6 xs) = some (Digits.pack 6 (3 :: xs)) := by
  have size : B 256 (Digits.pack 6 xs) := side256 xs room valid
  have fit : Digits.pack 6 xs < budget := big limitCap (grow size (by decide))
  have keep : (Code.pair (Code.const 3) Code.id).evaln budget (Digits.pack 6 xs) =
      some (Nat.pair 3 (Digits.pack 6 xs)) :=
    pair_at _ _ _ _ _ (constHit (n:=3) fit (by decide +kernel)) (id_at _ fit)
  have digits : Digits.place 3 (Digits.digit xs) = Digits.digit (3 :: xs) := by
    funext j
    cases j <;> rfl
  have push := pushThree 6 xs.length le_rfl room (Digits.digit xs) (digitFour xs valid)
  rw [digits] at push
  have result : (Digits.push 6).evaln budget (Nat.pair 3 (Digits.pack 6 xs)) =
      some (Digits.pack 6 (3 :: xs)) := by
    simpa only [Digits.pack, List.length_cons] using push
  simp only [prefixSeparator, evaln_comp_frame, keep, Option.bind_some, result]

private theorem appendCell (xs : List Word) (room : xs.length < 64)
    (valid : ∀ t ∈ xs, t.val < 4) :
    (Scalar.code appendSeparator).evaln budget (Digits.pack 6 xs) =
      some (Digits.pack 6 (xs ++ [3])) := by
  let x := Digits.pack 6 xs
  let y := pair (pair fst (lit 3)) snd
  have full : x < budget := big limitCap (grow (side256 xs room.le valid) (by decide))
  have len : Hit budget (comp inc fst) x := by
    apply chain (f full)
    simp only [fst, x, Digits.pack, Nat.unpair_pair]
    exact i (room.trans_le (by decide +kernel))
  have args : Hit budget y x := both (both (f full) (constHit full (by decide +kernel))) (s full)
  have spec : Scalar.value y x = Nat.pair (Nat.pair xs.length 3) (Digits.block 6 (Digits.digit xs)) := by
    simp only [x, y, pair, fst, snd, lit, Digits.pack, Nat.unpair_pair]
  have cell : Hit budget (comp (writeDigit 6) y) x := by
    apply chain args
    rw [spec]
    exact writeHit limitCap 6 0 xs.length 3 (by decide) (Nat.zero_le _) room
      (by decide) _ (digitFour xs valid)
  exact hitResult (both len cell) (append_exact xs room)

theorem suffixWrites (n : Nat) (xs : List Word) (room : xs.length+n ≤ 64)
    (valid : ∀ t ∈ xs, t.val < 4) :
    (suffixSeparators n).evaln budget (Digits.pack 6 xs) =
      some (Digits.pack 6 (xs ++ List.replicate n 3)) := by
  induction n with
  | zero =>
    simpa only [suffixSeparators, List.replicate_zero, List.append_nil] using
      id_at _ (big limitCap (grow (side256 xs (by omega) valid) (by decide)))
  | succ n ih =>
    rw [suffixSeparators, evaln_comp_frame, ih (by omega), Option.bind_some]
    let stage := xs ++ List.replicate n (3 : Word)
    have stageRoom : stage.length < 64 := by simp only [stage, List.length_append, List.length_replicate]; omega
    have stageValid : ∀ t ∈ stage, t.val < 4 := by
      intro t member
      simp only [stage, List.mem_append, List.mem_replicate] at member
      rcases member with old | added
      · exact valid t old
      · rw [added.2]; decide
    simpa only [stage, List.append_assoc, List.replicate_succ'] using appendCell stage stageRoom stageValid

private theorem paint (n : Nat) (within : n ≤ 103493) :
    payload.evaln budget (packed n) =
      some (Digits.pack 6 (bits.map fun b => if b then 2 else 1)) := by
  let x := packed n
  let first := Six.start 6 (initial Six.table bits)
  have fit : x < budget := (LoadedCap.packed_size n (within.trans (by decide))).2
  have left := project_left (bitCode bits) n fit
  have loaded : (ImportWord.loader 6).evaln budget (bitCode bits) = some first :=
    bounded_loader bits (by decide +kernel)
  have firstFit : first < budget := by decide +kernel
  have right := project_right first.unpair.1 first.unpair.2 (by rw [Nat.pair_unpair]; exact firstFit)
  rw [Nat.pair_unpair] at right
  have describe : first.unpair.2 = Digits.pack 6 (bits.map fun b => if b then 2 else 1) := by
    simp only [first, Six.start, Six.frame, initial, Nat.unpair_pair]
  simp only [payload, evaln_comp_frame, show Nat.pair (bitCode bits) n = packed n from rfl] at left ⊢
  rw [left, Option.bind_some, loaded, Option.bind_some, right, describe]

private theorem indexedHit (xs : List Word) (room : xs.length ≤ 64)
    (valid : ∀ t ∈ xs, t.val < 4) :
    Hit budget asIndexed (Digits.pack 6 xs) := by
  have hx : B 1024 (Digits.pack 6 xs) := grow (side256 xs room valid) (by decide)
  have fit := big limitCap hx
  have zero : Hit budget (lit 0) (Digits.pack 6 xs) := constHit (n:=0) fit (by decide +kernel)
  have one : Hit budget (lit 1) (Digits.pack 6 xs) := constHit (n:=1) fit (by decide +kernel)
  exact both (both zero (both (fixed limitCap hx (by decide)) (both one (f fit))))
    (both zero (both (s fit) zero))

/-- The live loader composes the actual painted cells, leading separator and
all five successive writes, then installs the original complete window. -/
theorem fixture_load_evaln (n : Nat) (within : n ≤ 103493) :
    let source := normalizingTarget.initial bits
    load.evaln budget (packed n) =
      some (frame 0 source.state.val (Window.place source.tape 256 128)) := by
  let source := normalizingTarget.initial bits
  let xs : List Word := bits.map fun b => if b then 2 else 1
  let right := (3 : Word) :: xs ++ List.replicate 5 3
  have xsLength : xs.length = 50 := by decide +kernel
  have xsValid : ∀ t ∈ xs, t.val < 4 := by
    intro t mem
    obtain ⟨b,_,rfl⟩ := List.mem_map.mp mem
    cases b <;> decide
  have prefixValid : ∀ t ∈ (3 : Word) :: xs, t.val < 4 := by
    intro t mem
    rcases List.mem_cons.mp mem with rfl | member
    · decide
    · exact xsValid _ member
  have rightValid : ∀ t ∈ right, t.val < 4 := by
    intro t mem
    change t ∈ ((3 : Word) :: xs) ++ List.replicate 5 3 at mem
    simp only [List.mem_append, List.mem_replicate] at mem
    rcases mem with before | after
    · exact prefixValid _ before
    · rw [after.2]; decide
  have rightRoom : right.length ≤ 64 := by
    simp only [right, List.length_cons, List.length_append, List.length_replicate, xsLength]
    decide
  have body : homeBody.evaln budget (packed n) = some (Digits.pack 6 right) := by
    have separator := putFirst xs (by omega) xsValid
    have rest := suffixWrites 5 ((3 : Word) :: xs)
      (by simp only [List.length_cons, xsLength]; decide) prefixValid
    simp only [homeBody, evaln_comp_frame, paint n within, xs, Option.bind_some, separator, rest, right,
      List.cons_append]
  have layout : source.tape.right = right := (normalizing_initial_layout bits).2
  have semantic : (Scalar.code asIndexed).eval (Digits.pack 6 right) =
      Part.some (frame 0 source.state.val (Window.place source.tape 256 128)) := by
    have old := load_exact bits n (by decide +kernel)
    rw [load, comp_eval, body_exact bits n (by decide +kernel), Part.bind_some, layout] at old
    exact old
  have hit := hitResult (indexedHit right rightRoom rightValid) semantic
  change _ = some (frame 0 source.state.val (Window.place source.tape 256 128))
  simp only [load, evaln_comp_frame, body, Option.bind_some, hit]

theorem fixture_withFuel_evaln (n : Nat) (within : n ≤ 103493) :
    let source := normalizingTarget.initial bits
    withFuel.evaln (2^4096) (packInput (bits,n)) =
      some (Nat.pair (frame 0 source.state.val (Window.place source.tape 256 128)) n) := by
  intro source
  have fit : packed n < budget := (LoadedCap.packed_size n (within.trans (by decide))).2
  have fuel := project_right (bitCode bits) n fit
  exact pair_at _ _ _ _ _ (fixture_load_evaln n within) fuel

theorem fixture_pair_below (n : Nat) (within : n ≤ 103493) :
    let source := normalizingTarget.initial bits
    Nat.pair (frame 0 source.state.val (Window.place source.tape 256 128)) n < 2^2048 :=
  with_fuel_bound bits n (by decide +kernel) (within.trans_lt (by decide +kernel))

#print axioms slideFourHit
#print axioms suffixWrites
#print axioms fixture_load_evaln
#print axioms fixture_withFuel_evaln
#print axioms fixture_pair_below

end Roadmap45.IndexedWindow.L2Input
