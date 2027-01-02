import NormalReadout
import ObservationHit
import BoundedDigit
import LoadedCap

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.NormalReadout

open Nat.Partrec (Code)
open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.P4Radix
open D5.S0.Rewriting.P4Radix.LoadCheck
open D5.S0.Rewriting.TypedSKValueCodec (bitCode)
open Roadmap45.RandomAccessTape (Window)
open Roadmap45.IndexedWindow.Bounded (enough big fixed lessHit tinyChoice readHit dataWidth)
open Roadmap45.IndexedTapeBlock (readDigit)
open Roadmap45.LoadedCap (bits subject)
open Checker.Wide (evaln_comp_frame)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd lit inc comp pair
  positive choose add sub add_value sub_value from D5.S0.Rewriting.TypedSKRunCode
open private addBounded frameTagHit from ObservationHit
open private project_left project_right pair_at from LoadedCap
open private constant constant_value D5.S0.Rewriting.P4Radix.Checker.small from SharedROM
open private equalFlag lessFlag equalFlag_value lessFlag_value from PairBoundaryCode

local notation "budget" => Roadmap45.LoadedCap.cap

private theorem enoughCap : enough budget := by unfold enough LoadedCap.cap; decide +kernel
private theorem capShape : (budget - 1) + 1 = budget := by
  have pos : 0 < budget := Nat.two_pow_pos _
  omega

private theorem valueFits {x : Nat} (hx : B 2048 x) : x < budget :=
  ok hx (by decide +kernel)

private theorem wrapOne {x : Nat} (hx : B 2048 x) : Nat.pair x 1 < budget :=
  bound hx (by decide : 1 < 2^2048)

private theorem wrapZero {x : Nat} (hx : B 2048 x) : Nat.pair x 0 < budget-1 := by
  have step := Nat.pair_lt_pair_right x (by decide : 0 < 1)
  have top := wrapOne hx
  omega

/-- The exact original choice on a wider frame. Its base is a small concrete
literal. The outer pair and decreased recursive entry are checked separately. -/
private theorem wideChoose {x a : Nat} {p z : Scalar} (hx : B 2048 x) (ha : a ≤ 1)
    (test : Hit budget p x) (flag : B 512 (Scalar.value p x))
    (nonzero : Scalar.value p x ≠ 0 → Hit budget z x) :
    Hit budget (choose p (lit a) z) x := by
  have xFit := valueFits hx
  have aFit : a < budget := ha.trans_lt (by decide +kernel)
  have base : Hit budget (lit a) x := constHit xFit aFit
  have box0 := wrapZero hx
  have box1 := wrapOne hx
  have xBefore : x < budget-1 := (Nat.left_le_pair _ _).trans_lt box0
  have aBefore : a < budget-1 := ha.trans_lt (by decide +kernel)
  have before : Hit (budget-1) (lit a) x := constHit xBefore aBefore
  have tiny : Nat.pair 0 a ≤ 1 := by
    rcases (show a = 0 ∨ a = 1 by omega) with rfl | rfl <;> decide
  have afterPair : Nat.pair x (Nat.pair 0 a) < budget :=
    bound hx (tiny.trans_lt (by decide : 1 < 2^2048))
  have pre := both (idHit xFit) (chain test (flagHit enoughCap flag))
  have ready : (Code.pair Code.id (Code.comp (Scalar.code positive) (Scalar.code p))).evaln budget x =
      some (Nat.pair x (if Scalar.value p x = 0 then 0 else 1)) := pre
  simp only [Hit, choose, evaln_comp_frame, ready, Option.bind_some]
  by_cases choice : Scalar.value p x = 0
  · rw [ite_eq_left choice, ite_eq_left choice]
    have box0' : Nat.pair x 0 ≤ budget-1 := by omega
    rw [← capShape, Code.evaln.eq_8]
    simp only [box0', Option.bind_eq_bind, Nat.unpaired, Nat.unpair_pair, capShape]
    exact base
  · rw [ite_eq_right choice, ite_eq_right choice]
    have prev : (Code.prec (Scalar.code (lit a)) (.comp (Scalar.code z) .left)).evaln
        (budget-1) (Nat.pair x 0) = some a := by
      generalize hk : budget-1 = k at before box0 ⊢
      cases k with
      | zero => omega
      | succ k =>
        simp only [Code.evaln.eq_8, Nat.lt_succ_iff.mp box0, Option.bind_eq_bind,
          Nat.unpaired, Nat.unpair_pair]
        exact before
    have box1' : Nat.pair x 1 ≤ budget-1 := by omega
    have after' : Nat.pair x (Nat.pair 0 a) ≤ budget-1 := by omega
    have left' : Code.left.evaln budget (Nat.pair x (Nat.pair 0 a)) = some x := by
      rw [← capShape, Code.evaln.eq_4]
      simp [after', Nat.unpair_pair]
    rw [← capShape, Code.evaln.eq_8]
    simp only [box1', Option.bind_eq_bind, Nat.unpaired, Nat.unpair_pair, _root_.guard, ite_true, Option.pure_def, Option.bind_some, capShape, evaln_comp_frame]
    change ((Code.prec (Scalar.code (lit a)) (.comp (Scalar.code z) .left)).evaln
      (budget-1) (Nat.pair x 0)).bind (fun a => (Code.left.evaln budget (Nat.pair x (Nat.pair 0 a))).bind
        (Code.evaln budget (Scalar.code z))) = _
    rw [prev, Option.bind_some, left', Option.bind_some]
    exact nonzero choice

private theorem normalDigitFour (v : Nat) : Digits.digit (initial Six.table bits).tape.right v < 4 := by
  let l : List Word := bits.map fun b => if b then 2 else 1
  change (l[v]?.getD 0).val < 4
  by_cases has : v < l.length
  · rw [List.getElem?_eq_getElem has, Option.getD_some]
    have inside := List.getElem_mem (l:=l) has
    obtain ⟨b,_,eq⟩ := List.mem_map.mp inside
    rw [← eq]
    cases b <;> decide
  · rw [List.getElem?_eq_none (by omega)]
    decide

private theorem inputWidth (w : Window) (inv : w.Invariant) (size : w.cells.size = 256)
    (alphabet : Alphabet w) : B 2048 (checkIn bits w 5) := by
  have input : B 512 (bitCode bits) := by unfold B; decide +kernel
  have orig : B 512 (originalBlock bits) := dataWidth 6 (by decide) _ normalDigitFour
  exact bound (bound input orig) (frame_bound w inv size alphabet 5 0 (by decide) (by decide))

private theorem fixedWide {x n : Nat} (hx : B 2048 x) (hn : n < budget) :
    Hit budget (constant n) x := by
  have full := valueFits hx
  have smallHit (v : Nat) (lt : v < budget) : Hit budget (D5.S0.Rewriting.P4Radix.Checker.small v) x :=
    both (constHit full ((Nat.unpair_left_le _).trans_lt lt))
      (constHit full ((Nat.unpair_right_le _).trans_lt lt))
  exact both (smallHit _ ((Nat.unpair_left_le _).trans_lt hn))
    (smallHit _ ((Nat.unpair_right_le _).trans_lt hn))

private theorem relativeOn {x : Nat} (hx : B 2048 x) (w : Window)
    (inv : w.Invariant) (size : w.cells.size = 256) (alphabet : Alphabet w)
    (pos : Scalar.value (comp index snd) x = w.pos) (block : x.unpair.2.unpair.2 = data w)
    (j : Nat) (jBound : j ≤ 50) (inside : w.pos+j < 256) :
    Hit budget (relative j) x := by
  have full := valueFits hx
  have rightFit := subR full
  have tleft := subL rightFit
  have loc := subR tleft
  have posHit : Hit budget (comp index snd) x :=
    chain (s full) (left (right (f rightFit) tleft) loc)
  have off : Hit budget (constant j) x := fixedWide hx (jBound.trans_lt (by decide +kernel))
  have summed := addBounded enoughCap posHit off (by rw [pos]; have room := inv.1.2; rw [size] at room; omega)
    (by rw [constant_value]; omega)
  -- The read consumes the data coordinate, not the outer double frame.
  have datHit : Hit budget (comp snd snd) x := right (s full) rightFit
  have arg : Scalar.value (pair (add (comp index snd) (constant j)) (comp snd snd)) x =
      Nat.pair (w.pos+j) (Digits.block 8 fun i => (w.read i).val) := by
    simp only [pair, add_value, pos, constant_value]
    change Nat.pair (w.pos+j) x.unpair.2.unpair.2 = _
    rw [block]
    rfl
  have read : Hit budget (readDigit 8) (Nat.pair (w.pos+j) (Digits.block 8 fun i => (w.read i).val)) :=
    readHit enoughCap 8 0 (w.pos+j) (by decide) (Nat.zero_le _) (by omega) _ alphabet
  have call : Hit budget (readDigit 8) (Scalar.value (pair (add (comp index snd) (constant j)) (comp snd snd)) x) :=
    arg.symm ▸ read
  exact chain (both summed datHit) call

private theorem originalOn {x : Nat} (hx : B 2048 x)
    (block : x.unpair.1.unpair.2 = originalBlock bits) (j : Nat) (jBound : j ≤ 50) :
    Hit budget (original j) x := by
  have full := valueFits hx
  have off : Hit budget (constant j) x := fixedWide hx (jBound.trans_lt (by decide +kernel))
  apply chain (both off (right (f full) (subL full)))
  simp only [pair, constant_value, comp, snd, fst, block, originalBlock]
  exact readHit enoughCap 6 0 j (by decide) (Nat.zero_le _) (by omega) _ normalDigitFour

private theorem equalDigits (a b : Nat) (ha : a < 4) (hb : b < 4) :
    Hit budget equalFlag (Nat.pair a b) := by
  let x := Nat.pair a b
  have xSmall : B 4 x := bound (p:=2) ha hb
  have hx : B 1024 x := grow xSmall (by decide)
  have full := big enoughCap hx
  have after : x+1 < budget := by
    have xLess : x < 2^4 := xSmall
    have plenty : 16 < budget := by decide +kernel
    omega
  have test := chain (i full) (f after)
  have flag : B 512 (Scalar.value (comp fst inc) x) := by
    change (x+1).unpair.1 < 2^512
    have xLess : x < 2^4 := xSmall
    have left := Nat.unpair_left_le (x+1)
    omega
  exact tinyChoice enoughCap hx test flag 1 0 le_rfl (by decide)

/-- No step is dispatched on a cast-down version of the input.
The double frame remains the actual subject of each original comparison. -/
theorem prefixMatchesHit (w : Window) (inv : w.Invariant) (size : w.cells.size = 256)
    (alphabet : Alphabet w) (n : Nat) (nBound : n ≤ 50) (inside : w.pos+n ≤ 256) :
    Hit budget (prefixMatches n) (checkIn bits w 5) := by
  let x := checkIn bits w 5
  have hx : B 2048 x := inputWidth w inv size alphabet
  have pos : Scalar.value (comp index snd) x = w.pos := by
    simp only [x, checkIn, frame, index, location, comp, fst, snd, Nat.unpair_pair]
  have rd : x.unpair.2.unpair.2 = data w := by simp only [x, checkIn, frame, Nat.unpair_pair]
  have orig : x.unpair.1.unpair.2 = originalBlock bits := by simp only [x, checkIn, Nat.unpair_pair]
  induction n with
  | zero => exact constHit (valueFits hx) (by decide +kernel)
  | succ n ih =>
    have relativeHit := relativeOn hx w inv size alphabet pos rd n (by omega) (by omega)
    have originalHit := originalOn hx orig n (by omega)
    have relativeVal : Scalar.value (relative n) x = (w.read (w.pos+n)).val :=
      relative_exact bits w 5 n (by omega)
    have originalVal : Scalar.value (original n) x = Digits.digit (initial Six.table bits).tape.right n :=
      original_exact bits w 5 n (by omega)
    have test : Hit budget (agrees n) x := by
      apply chain (both relativeHit originalHit)
      simp only [pair, relativeVal, originalVal]
      exact equalDigits _ _ (alphabet _) (normalDigitFour _)
    have flag : B 512 (Scalar.value (agrees n) x) := by
      simp only [agrees, comp, pair, equalFlag_value]
      exact LoadCheck.small (by decide) (by split <;> omega)
    exact wideChoose hx (by decide) test flag (fun _ => ih (by omega) (by omega))

private theorem equalWide {x target : Nat} {a : Scalar} (hx : B 2048 x)
    (ha : Hit budget a x) (av : Scalar.value a x ≤ 64) (tv : target ≤ 64) :
    Hit budget (isEqual a target) x := by
  have litH : Hit budget (lit target) x :=
    constHit (valueFits hx) (tv.trans_lt (by decide +kernel))
  have l := subHit enoughCap ha litH av tv
  have r := subHit enoughCap litH ha tv av
  have diff := addBounded enoughCap l r
    (by simp only [sub_value, lit]; omega) (by simp only [sub_value, lit]; omega)
  have flag : B 512 (Scalar.value (add (sub a (lit target)) (sub (lit target) a)) x) := by
    simp only [add_value, sub_value, lit, B]
    omega
  exact wideChoose hx le_rfl diff flag
    (fun _ => constHit (valueFits hx) (by decide +kernel))

private theorem flagBound {x : Nat} {a : Scalar} {t : Nat}
    (h : Scalar.value a x = t) (ht : t ≤ 1) : B 512 (Scalar.value a x) :=
  h ▸ LoadCheck.small (by decide) ht

private theorem stopFieldHit {x : Nat} (h : x < budget) : Hit budget (comp tag snd) x :=
  chain (s h) (frameTagHit (subR h))

private theorem lengthFieldHit {x : Nat} (h : x < budget) : Hit budget (comp snd (comp lengths snd)) x := by
  -- The reassociation is a property of guarded evaluation, so check the middle call.
  have leftHit : Hit budget (comp lengths snd) x := by
    apply chain (s h)
    have h1 := subR h
    have h2 := subL h1
    have h3 := subR h2
    exact chain (right (f h1) h2) (s h3)
  exact right leftHit (subR (subR (subL (subR h))))

private theorem produceHit {x : Nat} (h : x < budget) : Hit budget (pair (lit 5) (comp fst fst)) x :=
  both (constHit h (by decide +kernel)) (left (f h) (subL h))

private theorem gateOne {x : Nat} {p z : Scalar} (test : Scalar.value p x = 1) :
    Scalar.value (choose p (lit 0) z) x = Scalar.value z x := by
  simp only [choose, test, one_ne_zero, ite_false]

private theorem guardSyntax (n : Nat) : guard n =
    choose (isEqual (comp tag snd) 5) (lit 0) (choose (isEqual (comp fst (comp fst fst)) n) (lit 0)
      (choose (comp lessFlag (pair (constant n) (comp snd (comp lengths snd)))) (lit 0)
        (choose (isEqual (relative n) 3) (lit 0) (prefixMatches n)))) := rfl

private theorem normalSyntax (n : Nat) : normal n =
    choose (guard n) (lit 0) (pair (lit 5) (comp fst fst)) := rfl

private theorem gateBoth {x : Nat} {p z : Scalar} (hx : B 2048 x)
    (test : Hit budget p x) (one : Scalar.value p x = 1)
    (body : Hit budget z x ∧ Scalar.value z x = 1) :
    Hit budget (choose p (lit 0) z) x ∧ Scalar.value (choose p (lit 0) z) x = 1 :=
  ⟨wideChoose hx (by decide) test (flagBound one le_rfl) (fun _ => body.1),
    (gateOne one).trans body.2⟩

private theorem combineGuards {x n : Nat} (hx : B 2048 x)
    (hs : Hit budget (isEqual (comp tag snd) 5) x)
    (ht : Scalar.value (isEqual (comp tag snd) 5) x = 1)
    (hw : Hit budget (isEqual (comp fst (comp fst fst)) n) x)
    (hv : Scalar.value (isEqual (comp fst (comp fst fst)) n) x = 1)
    (hr : Hit budget (comp lessFlag (pair (constant n) (comp snd (comp lengths snd)))) x)
    (hl : Scalar.value (comp lessFlag (pair (constant n) (comp snd (comp lengths snd)))) x = 1)
    (hd : Hit budget (isEqual (relative n) 3) x)
    (he : Scalar.value (isEqual (relative n) 3) x = 1)
    (hp : Hit budget (prefixMatches n) x ∧ Scalar.value (prefixMatches n) x = 1) :
    Hit budget (guard n) x ∧ Scalar.value (guard n) x = 1 := by
  rw [guardSyntax]
  exact gateBoth hx hs ht (gateBoth hx hw hv (gateBoth hx hr hl (gateBoth hx hd he hp)))

private theorem normalBranch {x n : Nat} (hx : B 2048 x)
    (tested : Hit budget (guard n) x ∧ Scalar.value (guard n) x = 1) :
    (Scalar.code (normal n)).evaln budget x = some (Nat.pair 5 x.unpair.1.unpair.1) := by
  let z := pair (lit 5) (comp fst fst)
  have produced : Hit budget z x := produceHit (valueFits hx)
  have success : Hit budget (choose (guard n) (lit 0) z) x :=
    wideChoose hx (by decide) tested.1 (flagBound tested.2 le_rfl) (fun _ => produced)
  have val := gateOne (z:=z) tested.2
  exact success.trans (congrArg some val)

private theorem comparisonGuard {w : Window} (inv : w.Invariant)
    (size : w.cells.size = 256) (alphabet : Alphabet w) (present : 50 < w.rightLen)
    (prefixEq : ∀ i < 50, (w.read (w.pos+i)).val = Digits.digit (initial Six.table bits).tape.right i)
    (delimiter : w.read (w.pos+50) = 3) :
    Hit budget (guard 50) (checkIn bits w 5) ∧ Scalar.value (guard 50) (checkIn bits w 5) = 1 := by
  let x := checkIn bits w 5
  have hx : B 2048 x := inputWidth w inv size alphabet
  have full := valueFits hx
  have room := inv.1.2
  rw [size] at room
  have inside : w.pos+50 < 256 := by omega
  let stopField := comp tag snd
  let widthField := comp fst (comp fst fst)
  let lengthField := comp snd (comp lengths snd)
  let stopTest := isEqual stopField 5
  let widthTest := isEqual widthField 50
  let roomTest := comp lessFlag (pair (constant 50) lengthField)
  let sepTest := isEqual (relative 50) 3
  have stopHit : Hit budget stopField x := stopFieldHit full
  have widthHit : Hit budget widthField x := frameTagHit full
  have lenHit : Hit budget lengthField x := lengthFieldHit full
  have tval : Scalar.value stopField x = 5 := by
    simp only [x, checkIn, frame, stopField, tag, comp, fst, snd, Nat.unpair_pair]
  have wval : Scalar.value widthField x = 50 := by
    simp only [x, checkIn, widthField, comp, fst, Nat.unpair_pair, bitCode, LoadedCap.subject_exact.1]
  have lval : Scalar.value lengthField x = w.rightLen := by
    simp only [x, checkIn, frame, lengthField, lengths, location, comp, fst, snd, Nat.unpair_pair]
  have sepVal : Scalar.value (relative 50) x = 3 :=
    (relative_exact bits w 5 50 inside).trans (congrArg Fin.val delimiter)
  have pos : Scalar.value (comp index snd) x = w.pos := by
    simp only [x, checkIn, frame, index, location, comp, fst, snd, Nat.unpair_pair]
  have blk : x.unpair.2.unpair.2 = data w := by simp only [x, checkIn, frame, Nat.unpair_pair]
  have hstop : Hit budget stopTest x := equalWide hx stopHit (by rw [tval]; decide) (by decide)
  have hwidth : Hit budget widthTest x := equalWide hx widthHit (by rw [wval]; decide) (by decide)
  have hroom : Hit budget roomTest x := by
    have cons := both (fixedWide (n:=50) hx (by decide +kernel)) lenHit
    have call : Hit budget lessFlag (Scalar.value (pair (constant 50) lengthField) x) := by
      simp only [pair, constant_value, lval]
      exact lessHit enoughCap (by decide) (by omega)
    exact chain cons call
  have hsep : Hit budget sepTest x :=
    equalWide hx (relativeOn hx w inv size alphabet pos blk 50 le_rfl inside) (by rw [sepVal]; decide) (by decide)
  have oneStop : Scalar.value stopTest x = 1 := by simp [stopTest, isEqual_exact, tval]
  have oneWidth : Scalar.value widthTest x = 1 := by simp [widthTest, isEqual_exact, wval]
  have oneRoom : Scalar.value roomTest x = 1 := by simp [roomTest, comp, pair, constant_value, lval, lessFlag_value, present]
  have oneSep : Scalar.value sepTest x = 1 := by simp [sepTest, isEqual_exact, sepVal]
  have onePrefix : Scalar.value (prefixMatches 50) (checkIn bits w 5) = 1 :=
    (comparisons bits w 5 50 (Nat.le_of_lt inside) (by decide)).mpr prefixEq
  have pref := prefixMatchesHit w inv size alphabet 50 le_rfl (Nat.le_of_lt inside)
  exact combineGuards (n:=50) hx hstop oneStop hwidth oneWidth hroom oneRoom hsep oneSep ⟨pref, onePrefix⟩

private theorem paintAtCap :
    paintInput.evaln budget (bitCode bits) = some (originalBlock bits) := by
  let first := Six.start 6 (initial Six.table bits)
  have loaded : (ImportWord.loader 6).evaln budget (bitCode bits) = some first :=
    bounded_loader bits (by decide +kernel)
  have firstFit : first < budget := by decide +kernel
  have r : Code.right.evaln budget first = some first.unpair.2 := by
    simpa only [Nat.pair_unpair] using
      project_right first.unpair.1 first.unpair.2 (by rw [Nat.pair_unpair]; exact firstFit)
  have rr : Code.right.evaln budget first.unpair.2 = some first.unpair.2.unpair.2 := by
    simpa only [Nat.pair_unpair] using
      project_right first.unpair.2.unpair.1 first.unpair.2.unpair.2
        (by rw [Nat.pair_unpair]; exact subR firstFit)
  have actual : first.unpair.2.unpair.2 = originalBlock bits := by
    simp only [first, Six.start, Six.frame, Digits.pack, Nat.unpair_pair, originalBlock]
  simp only [paintInput, evaln_comp_frame, loaded, Option.bind_some, r, rr, actual]

private theorem completeOutput {n input x y : Nat}
    (assemble : (Code.pair (.pair .left (.comp paintInput .left)) .right).evaln budget input = some x)
    (observe : (Scalar.code (normal n)).evaln budget x = some y) :
    (output n).evaln budget input = some y := by
  rw [output, evaln_comp_frame, assemble, Option.bind_some]
  exact observe

/-- Bounded output of the unchanged AST for the fixed identity subject. -/
theorem outputAtCap {w : Window} (inv : w.Invariant)
    (size : w.cells.size = 256) (alphabet : Alphabet w) (present : 50 < w.rightLen)
    (prefixEq : ∀ i < 50, (w.read (w.pos+i)).val = Digits.digit (initial Six.table bits).tape.right i)
    (delimiter : w.read (w.pos+50) = 3) :
    (output 50).evaln budget (Nat.pair (bitCode bits) (frame 5 0 w)) =
      some (Nat.pair 5 (bitCode bits)) := by
  let x := checkIn bits w 5
  let term := frame 5 0 w
  let input := Nat.pair (bitCode bits) term
  have hx : B 2048 x := inputWidth w inv size alphabet
  have entry : B 2048 input :=
    bound (by unfold B; decide +kernel) (frame_bound w inv size alphabet 5 0 (by decide) (by decide))
  have l := project_left (bitCode bits) term (valueFits entry)
  have r := project_right (bitCode bits) term (valueFits entry)
  have paintedInput : (Code.comp paintInput .left).evaln budget input = some (originalBlock bits) := by
    rw [evaln_comp_frame, l, Option.bind_some, paintAtCap]
  have keep := pair_at .left (.comp paintInput .left) input _ _ l paintedInput
  have compareIn : (Code.pair (.pair .left (.comp paintInput .left)) .right).evaln budget input = some x :=
    pair_at _ _ input _ _ keep r
  have observed := normalBranch (x:=checkIn bits w 5) (n:=50) hx
    (comparisonGuard inv size alphabet present prefixEq delimiter)
  have sameSubject : x.unpair.1.unpair.1 = bitCode bits := by
    simp only [x, checkIn, Nat.unpair_pair]
  exact completeOutput compareIn (observed.trans (congrArg some (congrArg (Nat.pair 5) sameSubject)))

#print axioms prefixMatchesHit
#print axioms outputAtCap

open private Roadmap45.RandomAccessTape.Window.read_place from WindowLoad

private def cells50 : List Word := bits.map fun b => if b then 2 else 1
private def terminalTape : Tape := ⟨[3, 0], cells50 ++ List.replicate 5 3 ++ List.replicate 5 0⟩

/-- The terminal window used by the retained normal-output driver. -/
def identityWindow : Window := Window.place terminalTape 256 129

private theorem identityInvariant : identityWindow.Invariant :=
  Window.place_invariant terminalTape 256 129 (by decide +kernel) (by decide +kernel)

private theorem identitySize : identityWindow.cells.size = 256 := by
  simp [identityWindow, Window.place]

private theorem identityPresent : 50 < identityWindow.rightLen := by
  change 50 < (cells50 ++ List.replicate 5 (3 : Word) ++ List.replicate 5 0).length
  simp only [List.length_append, List.length_replicate, cells50, List.length_map, LoadedCap.subject_exact.1]
  decide

private theorem digitOfFour (side : List Word) (valid : ∀ v ∈ side, v.val < 4) (i : Nat) :
    (side[i]?.getD (0 : Word)).val < 4 := by
  by_cases h : i < side.length
  · rw [List.getElem?_eq_getElem h, Option.getD_some]
    exact valid _ (List.getElem_mem h)
  · rw [List.getElem?_eq_none (by omega)]
    decide

private theorem identityAlphabet : Alphabet identityWindow := by
  intro i
  by_cases inside : i < 256
  · rw [identityWindow, Roadmap45.RandomAccessTape.Window.read_place _ _ _ _ inside]
    split
    · apply digitOfFour
      intro v hv
      simp only [terminalTape, List.mem_cons, List.not_mem_nil, or_false] at hv
      rcases hv with rfl | rfl <;> decide
    · apply digitOfFour
      intro v hv
      simp only [terminalTape, List.mem_append, or_assoc] at hv
      obtain data | three | zero := hv
      · obtain ⟨b, _, eq⟩ := List.mem_map.mp data
        rw [← eq]
        cases b <;> decide
      · rw [(List.mem_replicate.mp three).2]; decide
      · rw [(List.mem_replicate.mp zero).2]; decide
  · unfold Window.read
    rw [Array.getElem?_eq_none (by rw [identitySize]; omega)]
    decide

private theorem identityPrefix :
    ∀ i < 50, (identityWindow.read (identityWindow.pos+i)).val =
      Digits.digit (initial Six.table bits).tape.right i := by
  intro i bound
  change ((Window.place terminalTape 256 129).read (129+i)).val = (cells50[i]?.getD 0).val
  rw [Roadmap45.RandomAccessTape.Window.read_place _ _ _ _ (by omega), ite_eq_right (by omega),
    Nat.add_sub_cancel_left]
  have short : i < cells50.length := by simp only [cells50, List.length_map, LoadedCap.subject_exact.1]; exact bound
  simp only [terminalTape]
  rw [List.getElem?_append_left (by simp only [List.length_append, List.length_replicate]; omega),
    List.getElem?_append_left short]

private theorem identityDelimiter : identityWindow.read (identityWindow.pos+50) = 3 := by
  change (Window.place terminalTape 256 129).read (129+50) = 3
  rw [Roadmap45.RandomAccessTape.Window.read_place _ _ _ _ (by omega), ite_eq_right (by omega),
    Nat.add_sub_cancel_left]
  decide +kernel

theorem retainedIdentityOutput :
    (output 50).evaln budget (Nat.pair subject (frame 5 0 identityWindow)) =
      some (Nat.pair 5 subject) :=
  outputAtCap identityInvariant identitySize identityAlphabet identityPresent identityPrefix identityDelimiter

#print axioms retainedIdentityOutput

/-- Numeric boundary of the exact paired comparison input used by the driver. -/
theorem retainedFrameAndWidths :
    frame 5 0 identityWindow =
      123599308766788645296957006323694514663561341437034607816615027359932255432560139056601861169260081939180010662102663162273108635926771027554157622665941758075483186087490288973698089265966142978674079316441638037177927875091688481972511763347276085879546740893916898476613274525699071991390288960784014578119
    ∧ (Nat.pair subject (frame 5 0 identityWindow)).size = 2047
    ∧ (checkIn bits identityWindow 5).size = 2047
    ∧ Nat.pair 5 subject = 275195071602276774975177874350948559900126390623052601265566 :=
  by decide +kernel

theorem retainedCompare :
    (Scalar.code (prefixMatches 50)).evaln budget (checkIn bits identityWindow 5) = some 1 := by
  have within : identityWindow.pos + 50 ≤ 256 := by decide +kernel
  have hit := prefixMatchesHit identityWindow identityInvariant identitySize identityAlphabet 50 le_rfl within
  have val := (comparisons bits identityWindow 5 50 within (by decide)).mpr identityPrefix
  exact hit.trans (congrArg some val)

#print axioms retainedFrameAndWidths
#print axioms retainedCompare

end Roadmap45.IndexedWindow.NormalReadout
