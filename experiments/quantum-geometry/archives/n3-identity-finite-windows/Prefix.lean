import D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance
import D5.S0.Computability.WordNetwork.BiTagIndexedRuns

set_option autoImplicit false

namespace N3Index
open D5.S0.Computability.WordNetwork
open BiTagIndexedRuns (Blocks Cursor IndexedConfig)
open BiTagUniversalReduction (translate sourceLetters sourceControl sourceNativeStates)
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance
open D5.S0.Rewriting.TypedSK (Ty Term identity)
open Nat.Partrec (Code)
open Turing PartrecToTM2

def identityRequest : Request :=
  let a := Ty.atom 0
  let t := identity a
  ⟨[], t, .arr a a, ⟨222529,155971,t⟩⟩

private def nativeCell (bottom : Bool) (s : Γ') : Fin 1250 :=
  BiTagUniversalNumbering.alphabetIndex
    (bottom, Function.update (fun _ : K' => (none : Option Γ')) K'.main (some s))

private def dataLetter (s : Γ') : Fin sourceLetters :=
  BiTagTM0Ring.letterIndex 1250 (.plain (.cell (nativeCell false s)))

private def consLetter : Fin sourceLetters :=
  BiTagTM0Ring.letterIndex 1250 (.head (nativeCell true .cons))

private theorem digit_reverse (n : PosNum) : ∃ tail, (trPosNum n).reverse = .bit1 :: tail := by
  induction n with
  | one => exact ⟨[], rfl⟩
  | bit0 n ih =>
    obtain ⟨tail,h⟩ := ih
    exact ⟨tail ++ [.bit0], by simp [trPosNum, h]⟩
  | bit1 n ih =>
    obtain ⟨tail,h⟩ := ih
    exact ⟨tail ++ [.bit1], by simp [trPosNum, h]⟩

set_option backward.isDefEq.respectTransparency false in
private theorem numbered_head_tail (e : Nat) :
    BiTagUniversalNumbering.numberedInput e =
      nativeCell true .cons :: ((trNat e).reverse.map (nativeCell false)) := by
  have reverse : (trList [e]).reverse = Γ'.cons :: (trNat e).reverse := by
    simp [trList, List.reverse_append]
  simp only [BiTagUniversalNumbering.numberedInput, BiTagUniversalSource.inputTape, TM2to1.trInit,
    reverse]
  change nativeCell true .cons :: List.map BiTagUniversalNumbering.alphabetIndex
    (List.map (fun a : Γ' => ((false, Function.update (fun _ : K' => none) K'.main (some a)) :
      BiTagUniversalSource.Alphabet)) (trNat e).reverse) = _
  rw [List.map_map]
  rfl

private theorem ring_head {k : Nat} (q : Fin k) (e : Nat) :
    (BiTagTM0Ring.load (0 : Fin 1250) q
      (BiTagUniversalNumbering.numberedInput e)).ring =
      consLetter :: ((trNat e).reverse.map dataLetter) ++
        [BiTagTM0Ring.letterIndex 1250 (.plain .rightEdge),
         BiTagTM0Ring.letterIndex 1250 (.plain .leftEdge)] := by
  rw [numbered_head_tail]
  simp only [BiTagTM0Ring.load, BiTagTM0Ring.encodeConfig, BiTagTM0Ring.TapeLists.load,
    BiTagClockwise.Config.ring]
  congr 1
  change List.map (BiTagTM0Ring.letterIndex 1250)
    (List.map BiTagTM0Ring.Letter.plain
      (((List.map (nativeCell false) (trNat e).reverse).map BiTagTM0Ring.Plain.cell ++
        [BiTagTM0Ring.Plain.rightEdge, BiTagTM0Ring.Plain.leftEdge]) ++ [])) = _
  simp only [List.append_nil, List.map_append, List.map_map, List.map_cons, List.map_nil, Function.comp_def]
  rfl

private theorem original_ring (p : Code) (x : Nat) :
    (translate p x).afterTag =
      consLetter :: ((trNat (BiTagUniversalSource.query p x)).reverse.map dataLetter) ++
        [BiTagTM0Ring.letterIndex 1250 (.plain .rightEdge),
         BiTagTM0Ring.letterIndex 1250 (.plain .leftEdge)] := by
  unfold translate
  change (BiTagTM0Ring.load (BiTagUniversalNumbering.alphabetIndex default) _
    (BiTagUniversalNumbering.numberedInput _)).ring = _
  rw [BiTagUniversalNumbering.alphabet_blank]
  exact ring_head _ _

private theorem query_pos (p : Code) (x : Nat) : 0 < BiTagUniversalSource.query p x := by
  change 0 < 2 * (2 * Nat.pair p.encodeCode (Code.const x).encodeCode + 1) + 4
  omega

theorem original_two_letters (p : Code) (x : Nat) :
    ∃ rest, (translate p x).afterTag = consLetter :: dataLetter .bit1 :: rest := by
  rw [original_ring]
  have positive := query_pos p x
  generalize he : (BiTagUniversalSource.query p x : Num) = e
  cases e with
  | zero =>
    have h := congrArg (fun (a : Num) => (a : Nat)) he
    simp only [Num.to_of_nat] at h
    exact (Nat.ne_of_gt positive h).elim
  | pos n =>
    unfold trNat
    rw [he]
    obtain ⟨tail,h⟩ := digit_reverse n
    simp only [trNum, h, List.map_cons, List.cons_append]
    exact ⟨_, rfl⟩

private theorem indexed_right {q h : Nat} (p : BiTagInput.Input q h) :
    (BiTagIndexedRuns.load p).expand.tape.right = (BiTagInput.dataTape p).map encodeCell := by
  rw [BiTagIndexedRuns.expand_load]
  rfl

private theorem at_right (p : Code) (x : Nat) :
    ∃ suffix, (BiTagIndexedRuns.load (translate p x)).expand.tape.right =
      ((BiTagInput.eData sourceLetters (translate p x).tag ++
        BiTagInput.aData consLetter ++ BiTagInput.aData (dataLetter .bit1)).map encodeCell) ++ suffix := by
  obtain ⟨rest, digits⟩ := original_two_letters p x
  rw [indexed_right]
  have before : (translate p x).beforeTag = [] := rfl
  simp only [BiTagInput.dataTape, before, digits, List.flatMap_nil, List.nil_append,
    List.flatMap_cons, List.map_append, List.append_assoc]
  exact ⟨_, rfl⟩

private theorem scan_not_terminal {k : Nat} (q : Fin k) :
    (BiTagTM0Ring.stateIndex 1250 k (.some (.scan q))).val + 1 ≠
      BiTagTM0Ring.controls 1250 k + 2 := by
  have small := (BiTagTM0Ring.workerIndex 1250 k (.scan q)).isLt
  change (BiTagTM0Ring.workerIndex 1250 k (.scan q)).val + 1 ≠ _
  omega

private theorem original_tag_nonterminal (p : Code) (x : Nat) :
    (translate p x).tag.val + 1 ≠ sourceControl + 2 := by
  unfold translate
  change (BiTagTM0Ring.stateIndex 1250 sourceNativeStates (.some (.scan _))).val + 1 ≠ _
  exact scan_not_terminal _

private theorem digit_width (e : Nat) : (trNat e).length = e.size := by
  have sized (n : PosNum) : (trPosNum n).length = n.natSize := by
    induction n <;> simp [trPosNum, PosNum.natSize, *]
  have g (n : Num) : (trNum n).length = Nat.size (n : Nat) := by
    cases n with
    | zero => rfl
    | pos n =>
      simpa only [trNum, Num.cast_pos, PosNum.natSize_to_nat] using sized n
  simpa only [trNat, Num.to_of_nat] using g (e : Num)

theorem original_boundaries (p : Code) (x : Nat) :
    (BiTagInput.eData sourceLetters (translate p x).tag).length =
      8 * sourceLetters * ((translate p x).tag.val + 1) ∧
    (translate p x).afterTag.length = (BiTagUniversalSource.query p x).size + 3 := by
  constructor
  · rw [BiTagInput.eData, ite_eq_right (original_tag_nonterminal p x), List.length_replicate]
  · rw [original_ring]
    simp only [List.length_cons, List.length_append, List.length_map, List.length_reverse,
      List.length_nil, digit_width]

private theorem indexed_left {q h : Nat} (p : BiTagInput.Input q h) :
    (BiTagIndexedRuns.load p).expand.tape.left =
      ((BiTagInput.productionTape p ++
        List.replicate (2 * p.spacerBlocks) BiTagInput.g).reverse).map encodeCell := by
  rw [BiTagIndexedRuns.expand_load]
  rfl

private theorem left_exact (p : Code) (x : Nat) :
    ∃ tail, (BiTagIndexedRuns.load (translate p x)).expand.tape.left =
      (BiTagIndexedRuns.rulePrefix sourceLetters).expand ++ tail := by
  rw [indexed_left, BiTagIndexedRuns.expand_rulePrefix]
  have spacer : (translate p x).spacerBlocks = 0 := rfl
  simp only [BiTagInput.productionTape, spacer, Nat.mul_zero, List.replicate_zero,
    List.append_nil, List.reverse_append, List.map_append]
  exact ⟨_, rfl⟩


private def pad (c : Config) (left right : List Word) : Config :=
  ⟨c.state, ⟨c.tape.left ++ left, c.tape.right ++ right⟩⟩

private theorem tick_pad {states : Nat} (p : Program states) {c c' : Config}
    (hl : c.tape.left ≠ []) (hr : c.tape.right ≠ []) (l r : List Word)
    (step : D5.S0.Computability.WordNetwork.tick p c = .next c') :
    D5.S0.Computability.WordNetwork.tick p (pad c l r) = .next (pad c' l r) := by
  rcases c with ⟨state, ⟨left, right⟩⟩
  cases left with
  | nil => exact (hl rfl).elim
  | cons a left =>
    cases right with
    | nil => exact (hr rfl).elim
    | cons b right =>
      by_cases hs : state.val < states
      · by_cases hb : b.val < 4
        · cases inst : (p.rom[state.val])[b.val] with
          | halt e =>
            simp only [D5.S0.Computability.WordNetwork.tick, Tape.scan, List.headD_cons, dite_eq_left hs, dite_eq_left hb,
              inst] at step
            cases step
          | move s d q =>
            simp only [D5.S0.Computability.WordNetwork.tick, Tape.scan, List.headD_cons, dite_eq_left hs, dite_eq_left hb,
              inst] at step
            cases step
            cases d <;> simp only [pad, D5.S0.Computability.WordNetwork.tick, Tape.scan, List.headD_cons, List.cons_append,
              List.tail_cons, dite_eq_left hs, dite_eq_left hb, inst, Tape.update]
        · have bad : D5.S0.Computability.WordNetwork.tick p ⟨state, ⟨a :: left, b :: right⟩⟩ =
              .invalid .symbol := by
            unfold D5.S0.Computability.WordNetwork.tick
            rw [dite_eq_left hs]
            exact dite_eq_right hb
          rw [bad] at step
          cases step
      · simp only [D5.S0.Computability.WordNetwork.tick, dite_eq_right hs] at step
        cases step

private def safeAdvance {states : Nat} (p : Program states) : Nat → Config → Option Config
  | 0, c => some c
  | n + 1, c =>
    if c.tape.left.isEmpty || c.tape.right.isEmpty then none
    else
      match D5.S0.Computability.WordNetwork.tick p c with
      | .next c' => safeAdvance p n c'
      | _ => none

private theorem safe_for_all_suffixes {states : Nat} (p : Program states) (n : Nat)
    (c out : Config) (h : safeAdvance p n c = some out) (l r : List Word) :
    Advances p n (pad c l r) (pad out l r) := by
  induction n generalizing c with
  | zero =>
    cases h
    exact .zero _
  | succ n ih =>
    simp only [safeAdvance] at h
    split at h
    · cases h
    · rename_i inside
      cases step : D5.S0.Computability.WordNetwork.tick p c with
      | next c' =>
        rw [step] at h
        have hl : c.tape.left ≠ [] := by
          intro empty
          simp [empty] at inside
        have hr : c.tape.right ≠ [] := by
          intro empty
          simp [empty] at inside
        exact .more (tick_pad p hl hr l r step) (ih c' h)
      | halt | invalid =>
        rw [step] at h
        cases h

private def window (n : Nat) : Config :=
  ⟨⟨biTagReference.start.val, Nat.lt_of_lt_of_le biTagReference.start.isLt (by decide)⟩,
    ⟨(BiTagIndexedRuns.rulePrefix sourceLetters).take n, List.replicate n 1⟩⟩

private theorem take_expand (c : Cursor) (n : Nat) : c.take n = c.expand.take n := by
  induction n generalizing c with
  | zero => simp [Cursor.take]
  | succ n ih =>
    have h := c.expand_pop
    cases hp : c.pop with
    | none =>
      rw [hp] at h
      cases he : c.expand with
      | nil => simp [Cursor.take, hp]
      | cons a xs => rw [he] at h; cases h
    | some pair =>
      obtain ⟨a,next⟩ := pair
      rw [hp] at h
      cases he : c.expand with
      | nil => rw [he] at h; cases h
      | cons b xs =>
        rw [he] at h
        change some (a, next.expand) = some (b, xs) at h
        obtain ⟨same, tail⟩ := Prod.mk.inj (Option.some.inj h)
        simp [Cursor.take, hp, ih, same, tail]

private theorem right_zero_window {q h : Nat} (p : BiTagInput.Input q h) (n : Nat)
    (before : p.beforeTag = []) (width : n ≤ 8*q) :
    ∃ tail, (BiTagIndexedRuns.load p).expand.tape.right = List.replicate n 1 ++ tail := by
  rw [indexed_right]
  simp only [BiTagInput.dataTape, before, List.flatMap_nil, List.nil_append]
  have extend (k : Nat) (enough : n ≤ k) (t : List Complexity.Symbol) :
      ∃ tail, (List.replicate k BiTagInput.b ++ t).map encodeCell = List.replicate n 1 ++ tail := by
    have split := List.replicate_append_replicate
      (a := BiTagInput.b) (n := n) (m := k-n)
    rw [Nat.add_sub_of_le enough] at split
    rw [← split, List.append_assoc, List.map_append, List.map_replicate]
    exact ⟨_, rfl⟩
  unfold BiTagInput.eData
  split
  · simp only [List.append_assoc]
    apply extend
    have hmul : 8*q ≤ 8*q*(h+1) := by
      simpa using Nat.mul_le_mul_left (8*q) (show 1 ≤ h+1 by omega)
    exact width.trans (hmul.trans (Nat.le_add_right _ _))
  · rw [List.append_assoc]
    apply extend
    exact width.trans (by simpa using Nat.mul_le_mul_left (8*q) (show 1 ≤ p.tag.val+1 by omega))

private theorem original_window (p : Code) (x n : Nat) (size : n ≤ 8*sourceLetters) :
    ∃ l r, (BiTagIndexedRuns.load (translate p x)).expand = pad (window n) l r := by
  obtain ⟨ls,lh⟩ := left_exact p x
  obtain ⟨rs,rh⟩ := right_zero_window (translate p x) n rfl size
  let pre := (BiTagIndexedRuns.rulePrefix sourceLetters).expand
  have lsplit := List.take_append_drop n pre
  refine ⟨pre.drop n ++ ls, rs, ?_⟩
  change Config.mk _ ⟨(BiTagIndexedRuns.load (translate p x)).expand.tape.left,
    (BiTagIndexedRuns.load (translate p x)).expand.tape.right⟩ = _
  rw [lh,rh]
  simp only [pad, window, take_expand, ← List.append_assoc, lsplit, pre]
  rfl

def six : Program 6 := compile biTagReference (by decide)

private theorem tested512 : (safeAdvance six 512 (window 513)).isSome = true := by
  decide +kernel

private theorem prefix_512_checked (p : Code) (x : Nat) :
    ∃ last, Advances six 512 (BiTagIndexedRuns.load (translate p x)).expand last := by
  obtain ⟨l,r,h⟩ := original_window p x 513 (by decide)
  rw [h]
  cases H : safeAdvance six 512 (window 513) with
  | none =>
    have tested := tested512
    rw [H] at tested
    cases tested
  | some result => exact ⟨pad result l r, safe_for_all_suffixes six 512 _ _ H l r⟩


private def identityProgram : Code := programWithEvaluator
  (D5.S0.Rewriting.TypedSKRunCode.compile D5.S0.Rewriting.TypedSKExecutableAcceptance.normalizingTarget)

theorem identity_original_prefix :
    ∃ last, Advances six 512 (initial identityRequest) last := by
  have checked := prefix_512_checked identityProgram (pack identityRequest)
  rw [BiTagIndexedRuns.expand_load] at checked
  exact checked

private theorem advances_none {states : Nat} {p : Program states} {n : Nat} {a b : Config}
    (path : Advances p n a b) : D5.S0.Computability.WordNetwork.run p n a = none := by
  induction path with
  | zero => rfl
  | more step _ ih => rw [D5.S0.Computability.WordNetwork.run, step]; exact ih

theorem identity_no_result_512 :
    D5.S0.Computability.WordNetwork.run six 512 (initial identityRequest) = none := by
  obtain ⟨_, path⟩ := identity_original_prefix
  exact advances_none path

private def widthRows (c : Config) : Nat → List (Nat × Nat × Nat)
  | 0 => []
  | n+1 =>
    if c.tape.left.isEmpty || c.tape.right.isEmpty then []
    else match D5.S0.Computability.WordNetwork.tick six c with
      | .next next => (c.state.val, c.tape.scan.val, next.state.val) :: widthRows next n
      | _ => []

private def rowsWithIndex (rightStart : Nat) (c : Config) : Nat → List (Int × Nat × Nat × Nat)
  | 0 => []
  | n+1 =>
    if c.tape.left.isEmpty || c.tape.right.isEmpty then []
    else match D5.S0.Computability.WordNetwork.tick six c with
      | .next next =>
        let offset : Int := (rightStart : Int) - c.tape.right.length
        (offset, c.state.val, c.tape.scan.val, next.state.val) :: rowsWithIndex rightStart next n
      | _ => []

def probePrefix (args : List String) : IO Unit := do
  let x := pack identityRequest
  IO.println s!"request-width={x.size}; checking={identityRequest.evidence.checkingFuel}; evaluation={identityRequest.evidence.evaluationFuel}"
  unless x.size = 953 do throw (IO.userError "wrong N3 request")
  IO.println s!"q={sourceLetters}; guaranteed-E-prefix={8*sourceLetters}; head-symbol={consLetter.val}; first-high-bit-symbol={(dataLetter .bit1).val}"
  let lens := fun a : Fin sourceLetters => 8 * a.val + 4
  IO.println s!"first-two-A-block-lengths={[lens consLetter,lens (dataLetter .bit1)]}"
  let c := window 513
  let before ← IO.monoNanosNow
  let trace := widthRows c 512
  let some out := safeAdvance six 512 c | throw (IO.userError "window missed a required cell")
  let after ← IO.monoNanosNow
  unless trace.length = 512 do throw (IO.userError "physical trace ended early")
  IO.println s!"known-window={c.tape.left.length}/{c.tape.right.length}; original-moves={trace.length}; start={repr (trace.take 12)}"
  IO.println s!"tail={repr (trace.drop 504)}; end-state={out.state.val}; next-scan={out.tape.scan.val}; remaining-window={out.tape.left.length}/{out.tape.right.length}; ns={after-before}"
  if args.contains "trace" then
    let rows := rowsWithIndex c.tape.right.length c 512
    unless rows.map (fun w => w.2) = trace do throw (IO.userError "indexed rows differ")
    for (row, tick) in rows.zipIdx do
      IO.println s!"row {tick} offset={row.1} q={row.2.1} scan={row.2.2.1} next={row.2.2.2}"
  for n in [0,1,2,3] do
    let e := BiTagUniversalSource.query .zero n
    let tape := BiTagUniversalNumbering.numberedInput e
    let want := [nativeCell true .cons, nativeCell false .bit1]
    unless tape.take 2 = want do throw (IO.userError s!"small native prefix mismatch at {n}")
    IO.println s!"small x={n}; e={e}; size={e.size}; low4={e%16}; native-prefix={(tape.take 3).map Fin.val}"

#check original_two_letters
#check original_boundaries
#check identity_original_prefix
#check identity_no_result_512
#print axioms identity_original_prefix

-- Expose the exact bounded endpoint and its assembly with both original far lists.
theorem identity_window_path :
    ∃ l r out, initial identityRequest = pad (window 513) l r ∧
      safeAdvance six 512 (window 513) = some out ∧
      ∀ a b, Advances six 512 (pad (window 513) a b) (pad out a b) := by
  obtain ⟨l, r, h⟩ := original_window identityProgram (pack identityRequest) 513 (by decide)
  rw [BiTagIndexedRuns.expand_load] at h
  cases done : safeAdvance six 512 (window 513) with
  | none =>
    have tested := tested512
    rw [done] at tested
    cases tested
  | some out => exact ⟨l, r, out, h, rfl, safe_for_all_suffixes six 512 (window 513) out done⟩

private def printBoundary (i : Nat) (c : Config) : IO Unit := do
  let tapeDigits (xs : List Word) := String.ofList (xs.map (fun w => Char.ofNat (48 + w.val)))
  let offset : Int := 513 - (c.tape.right.length : Int)
  IO.println s!"boundary {i} {offset} {c.state.val} {tapeDigits c.tape.left} {tapeDigits c.tape.right}"

private def printBoundaries (i : Nat) (c : Config) : Nat → IO Unit
  | 0 => printBoundary i c
  | n + 1 => do
    printBoundary i c
    match D5.S0.Computability.WordNetwork.tick six c with
    | .next next => printBoundaries (i + 1) next n
    | _ => throw (IO.userError "prefix unexpectedly ended")

#print axioms identity_window_path

def runReceipt : IO Unit := do
  probePrefix ["trace"]
  printBoundaries 0 (window 513) 512

end N3Index

def main (_ : List String) : IO Unit := N3Index.runReceipt

