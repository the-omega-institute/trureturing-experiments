import Widen02
set_option autoImplicit false

namespace D5.S0.Rewriting.P4Radix.Checker.Wide
open D5.S0.Computability.WordNetwork
open Nat.Partrec (Code)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc pred comp pair
  choose guarded dispatch_value comp_eval from D5.S0.Rewriting.TypedSKRunCode
open private constant constant_value from SharedROM
open private lessFlag lessFlag_value from PairBoundaryCode
open private tail push length head state tag head_value tail_value push_value from Six03
open private command from ShortTick

/-- Keep the small instruction next to the left side, leaving the right side
as the outer coordinate. -/
private def inputFrame (cmd left right : Nat) : Nat := Nat.pair (Nat.pair cmd left) right

private def leftSide := comp snd fst
private def rightSide := snd
private def instruction := comp fst fst

private def front (net : Program 4008) (d : Nat) : Scalar :=
  pair (pair (command net d) leftSide) rightSide

private def less (idx : Scalar) (bound : Nat) : Scalar :=
  comp lessFlag (pair idx (constant bound))

/-- A failed width check returns a small code. A successful check runs the
selected producer directly, so its result does not enter a selection pair. -/
private def fitsThen (d : Nat) (count body : Scalar) : Scalar :=
  choose (less count (2^d)) (lit (Six.stop 3)) body

private def move (d : Nat) (s : Fin 4) (dir : Direction) : Scalar :=
  let l := leftSide
  let r := rightSide
  let next := fun (left right : Scalar) =>
    pair (pair (pair (lit 0) (comp fst instruction)) left) right
  let rest := comp (tail d) r
  let write := comp (push d) (pair (lit s.val) rest)
  match dir with
  | .stay => next l write
  | .left => fitsThen d (comp inc (comp pred (length r)))
      (next (comp (tail d) l) (comp (push d) (pair (comp (head d) l) write)))
  | .right => fitsThen d (length l) (next (comp (push d) (pair (lit s.val) l)) rest)

private theorem move_exact (net : Program 4008) (d : Nat) (t : Tape) (h : Six.fits d t)
    (s : Fin 4) (dir : Direction) (q : Fin 4008) (op : Nat) :
    Scalar.value (move d s dir)
        (inputFrame (Nat.pair q.val op) (Digits.pack d t.left) (Digits.pack d t.right)) =
      Six.observe d (Six.clip d (output net t (.move s dir q))) := by
  let w : Word := Fin.castLE (by decide) s
  have put (xs : List Word) : Scalar.value (push d) (Nat.pair s.val (Digits.pack d xs)) =
      Digits.pack d (w::xs) := push_value d w xs
  have l := h.1
  have r := h.2
  have cap : 0 < 2^d := by positivity
  cases dir <;> simp only [move, output, inputFrame, leftSide, rightSide, instruction, comp, fst,
    snd, lit, pair, inc, Nat.unpair_pair, fitsThen, choose, less, lessFlag_value, constant_value,
    length, pred, tail_value _ _ l, tail_value _ _ r, head_value, put, push_value, Six.clip,
    Six.fits, Tape.update, List.length_tail, List.length_cons, w]
  · rw [ite_eq_left (by constructor <;> omega)]
    rfl
  · simp only [Digits.pack, Nat.unpair_pair]
    by_cases ok : (t.right.length-1).succ < 2^d
    · simp only [ok, ite_true, one_ne_zero, ite_false, ite_eq_left (show t.left.length - 1 ≤ 2^d ∧
        t.right.length - 1 + 1 + 1 ≤ 2^d by omega)]
      rfl
    · simp only [ok, ite_false, eq_self, ite_true, ite_eq_right (show ¬(t.left.length - 1 ≤ 2^d ∧
        t.right.length - 1 + 1 + 1 ≤ 2^d) by omega)]
      rfl
  · simp only [Digits.pack, Nat.unpair_pair]
    by_cases ok : t.left.length < 2^d
    · simp only [ok, ite_true, one_ne_zero, ite_false, ite_eq_left (show t.left.length + 1 ≤ 2^d ∧
          t.right.length - 1 ≤ 2^d by omega)]
      rfl
    · simp only [ok, ite_false, eq_self, ite_true, ite_eq_right (show ¬(t.left.length + 1 ≤ 2^d ∧
          t.right.length - 1 ≤ 2^d) by omega)]
      rfl

/-- On the nonzero path, the zero case supplies only the small value zero.
The selected producer receives the original input and returns directly. -/
private def route (test zeroCase positiveCase : Scalar) : Scalar :=
  choose test (guarded (choose test (lit 1) (lit 0)) zeroCase) positiveCase

private theorem route_value (test zeroCase positiveCase : Scalar) (x : Nat) :
    Scalar.value (route test zeroCase positiveCase) x =
      if Scalar.value test x = 0 then Scalar.value zeroCase x else Scalar.value positiveCase x := by
  by_cases h : Scalar.value test x = 0 <;> simp [route, choose, guarded, lit, h]

private def select : Nat → Nat → Scalar → (Nat → Scalar) → Scalar
  | 0, offset, _, get => get offset
  | d+1, offset, idx, get =>
    let mid := offset + 2^d
    route (less idx mid) (select d mid idx get) (select d offset idx get)

private theorem select_value (d offset : Nat) (idx : Scalar) (get : Nat → Scalar) (x : Nat)
    (low : offset ≤ Scalar.value idx x) (high : Scalar.value idx x < offset + 2^d) :
    Scalar.value (select d offset idx get) x = Scalar.value (get (Scalar.value idx x)) x := by
  induction d generalizing offset with
  | zero =>
    have eq : offset = Scalar.value idx x := by simp at high; omega
    rw [select, eq]
  | succ d ih =>
    rw [Nat.pow_succ] at high
    simp only [select, route_value, less, comp, pair, constant_value, lessFlag_value]
    by_cases h : Scalar.value idx x < offset + 2^d
    · simp only [h, ite_true, one_ne_zero, ite_false]
      exact ih offset low h
    · simp only [h, ite_false, eq_self, ite_true]
      exact ih _ (by omega) (by omega)

private def operation (d op : Nat) : Scalar :=
  let s : Fin 4 := ⟨op%4, Nat.mod_lt _ (by decide)⟩
  if op < 12 then move d s (if op < 4 then .stay else if op < 8 then .left else .right)
  else if op < 14 then
    pair (pair (lit (Nat.pair (if op = 13 then 5 else 4) 0)) leftSide) rightSide
  else lit (Six.stop (if op = 14 then 1 else 2))

private def opcode := comp snd instruction

private def apply (d : Nat) : Scalar := select 4 0 opcode (operation d)

private theorem apply_value (net : Program 4008) (d : Nat) (t : Tape) (h : Six.fits d t)
    (i : Instruction 4008) :
    let w := i.toWords net.fits
    Scalar.value (apply d)
        (inputFrame (Nat.pair w.1.val w.2.val) (Digits.pack d t.left) (Digits.pack d t.right)) =
      Six.observe d (Six.clip d (output net t i)) := by
  intro w
  have valid : w.2.val < 2^4 := by
    cases i with
    | halt b => cases b <;> simp [w, Instruction.toWords]
    | move s dir q =>
      have l := s.isLt
      cases dir <;> simp only [w, Instruction.toWords, Fin.val_castLE] <;> omega
  rw [apply, select_value _ _ _ _ _ (Nat.zero_le _)
    (by simpa only [opcode, instruction, inputFrame, comp, fst, snd, Nat.unpair_pair,
       Nat.zero_add] using valid)]
  simp only [opcode, instruction, inputFrame, comp, fst, snd, Nat.unpair_pair]
  cases i with
  | halt b =>
    cases b <;> simp [w, Instruction.toWords, operation, output, Six.observe, Six.clip,
      Six.frame, leftSide, rightSide, pair, comp, fst, snd, lit]
  | move s dir q =>
    have hi := s.isLt
    cases dir <;> simp only [w, Instruction.toWords, Fin.val_castLE, operation]
    · rw [ite_eq_left (by omega), ite_eq_left hi, show (⟨s.val%4,_⟩ : Fin 4) = s from
        Fin.ext (Nat.mod_eq_of_lt hi)]
      exact move_exact net d t h s .stay q _
    · rw [ite_eq_left (by omega), ite_eq_right (by omega), ite_eq_left (by omega),
        show (⟨(4+s.val)%4,_⟩ : Fin 4) = s from Fin.ext (by change (4+s.val)%4 = s.val; omega)]
      exact move_exact net d t h s .left q _
    · rw [ite_eq_left (by omega), ite_eq_right (by omega), ite_eq_right (by omega),
        show (⟨(8+s.val)%4,_⟩ : Fin 4) = s from Fin.ext (by change (8+s.val)%4 = s.val; omega)]
      exact move_exact net d t h s .right q _

private def live (net : Program 4008) (d : Nat) : Scalar := comp (apply d) (front net d)

private theorem live_value (net : Program 4008) (d : Nat) (c : Config) (h : Six.fits d c.tape) :
    Scalar.value (live net d) (Six.start d c) = Six.observe d (Six.clip d (tick net c)) := by
  simp only [live, comp, pair, front, leftSide, rightSide, command, dispatch_value, state, fst, snd,
    lit, Six.start, Six.frame, Nat.unpair_pair, head_value, lessFlag_value, constant_value]
  rw [tick]
  by_cases q : c.state.val < 4008
  · rw [dite_eq_left q]
    by_cases s : c.tape.scan.val < 4
    · rw [dite_eq_left s]
      simp only [Tape.scan] at s ⊢
      simp only [q, s, ite_true, one_ne_zero, ite_false]
      have sel := lookup_value net ⟨_,q⟩ ⟨_,s⟩
      rw [sel]
      simp only [Program.wordTable, Vector.getElem_map]
      have next := apply_value net d c.tape h net.rom[c.state.val][(c.tape.right.headD 0).val]
      simp only [inputFrame, output] at next
      cases e : net.rom[c.state.val][(c.tape.right.headD 0).val] <;> rw [e] at next <;> exact next
    · rw [dite_eq_right s]
      simp only [Tape.scan] at s ⊢
      simp only [q, s, ite_true, one_ne_zero, ite_false, eq_self, Six.clip, Six.observe]
      rw [apply, select_value 4 0 _ _ _ (Nat.zero_le _) (by simp [opcode, instruction, comp, snd, fst])]
      simp [opcode, instruction, comp, fst, snd, operation, lit]
  · rw [dite_eq_right q]
    simp only [q, ite_false, eq_self, ite_true, Six.clip, Six.observe]
    rw [apply, select_value 4 0 _ _ _ (Nat.zero_le _) (by simp [opcode, instruction, comp, snd, fst])]
    simp [opcode, instruction, comp, fst, snd, operation, lit]

private def advance (net : Program 4008) (d : Nat) : Scalar :=
  route tag (live net d) arg

def step (net : Program 4008) (d : Nat) : Code := Scalar.code (advance net d)

theorem step_exact (net : Program 4008) (d : Nat) (c : Config) (h : Six.fits d c.tape) :
    (step net d).eval (Six.start d c) = Part.some (Six.observe d (Six.clip d (tick net c))) := by
  have liveTag : Scalar.value tag (Six.start d c) = 0 := by
    simp only [tag, comp, fst, Six.start, Six.frame, Nat.unpair_pair]
  rw [step, Scalar.correct, advance, route_value, liveTag, if_pos rfl]
  exact congrArg Part.some (live_value net d c h)

#print axioms step_exact
end D5.S0.Rewriting.P4Radix.Checker.Wide
