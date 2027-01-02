import SharedROM
set_option autoImplicit false
namespace D5.S0.Rewriting.P4Radix.Checker
open D5.S0.Computability.WordNetwork
open Nat.Partrec (Code)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc pred comp pair
  dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value from PairBoundaryCode
open private head tail push head_value tail_value push_value length from Six03

def cells (d : Nat) (t : Tape) : Nat := Nat.pair (Digits.pack d t.left) (Digits.pack d t.right)

def output (net : Program 4008) (t : Tape) (i : Instruction 4008) : Outcome :=
  match i with
  | .halt b => .halt b t
  | .move s dir q => .next ⟨Fin.castLE net.fits q, t.update s dir⟩

private def writeMove (d : Nat) (s : Fin 4) (dir : Direction) : Scalar :=
  let l := comp fst snd
  let r := comp snd snd
  let next := fun (left right : Scalar) =>
    pair (pair (comp (pair (lit 0) fst) fst) left) right
  let rest := comp (tail d) r
  let write := comp (push d) (pair (lit s.val) rest)
  let limit := fun (n body : Scalar) =>
    dispatch (comp lessFlag (pair n (lit (2^d)))) (lit (Six.stop 3)) body
  match dir with
  | .stay => next l write
  | .left => limit (comp inc (comp pred (length r)))
      (next (comp (tail d) l) (comp (push d) (pair (comp (head d) l) write)))
  | .right => limit (length l) (next (comp (push d) (pair (lit s.val) l)) rest)

private theorem move_value (net : Program 4008) (d : Nat) (t : Tape) (h : Six.fits d t)
    (s : Fin 4) (dir : Direction) (q : Fin 4008) (op : Nat) :
    Scalar.value (writeMove d s dir) (Nat.pair (Nat.pair q.val op) (cells d t)) =
      Six.observe d (Six.clip d (output net t (.move s dir q))) := by
  let w : Word := Fin.castLE (by decide) s
  have put (xs : List Word) : Scalar.value (push d) (Nat.pair s.val (Digits.pack d xs)) =
      Digits.pack d (w::xs) := push_value d w xs
  have l := h.1
  have r := h.2
  have cap : 0 < 2^d := by positivity
  cases dir <;> simp only [writeMove, output, cells, comp, fst, snd, lit, pair, inc,
    Nat.unpair_pair, dispatch_value, lessFlag_value, length, pred, tail_value _ _ l,
    tail_value _ _ r, head_value, put, push_value, Six.clip, Six.fits, Tape.update, List.length_tail,
    List.length_cons, w]
  · rw [ite_eq_left (by constructor <;> omega)]
    rfl
  · simp only [Digits.pack, Nat.unpair_pair]
    by_cases ok : (t.right.length-1).succ < 2^d
    · simp only [ok, ite_true, one_ne_zero, ite_false, ite_eq_left (show t.left.length - 1 ≤ 2^d ∧ t.right.length - 1 + 1 + 1 ≤ 2^d by omega)]
      rfl
    · simp only [ok, ite_false, eq_self, ite_true, ite_eq_right (show ¬(t.left.length - 1 ≤ 2^d ∧ t.right.length - 1 + 1 + 1 ≤ 2^d) by omega)]
      rfl
  · simp only [Digits.pack, Nat.unpair_pair]
    by_cases ok : t.left.length < 2^d
    · simp only [ok, ite_true, one_ne_zero, ite_false, ite_eq_left (show t.left.length + 1 ≤ 2^d ∧ t.right.length - 1 ≤ 2^d by omega)]
      rfl
    · simp only [ok, ite_false, eq_self, ite_true, ite_eq_right (show ¬(t.left.length + 1 ≤ 2^d ∧ t.right.length - 1 ≤ 2^d) by omega)]
      rfl

def token (d op : Nat) : Scalar :=
  let s : Fin 4 := ⟨op%4, Nat.mod_lt _ (by decide)⟩
  if op < 12 then writeMove d s (if op < 4 then .stay else if op < 8 then .left else .right)
  else if op < 14 then
    pair (pair (lit (Nat.pair (if op = 13 then 5 else 4) 0)) (comp fst snd)) (comp snd snd)
  else lit (Six.stop (if op = 14 then 1 else 2))

def applyToken (d : Nat) : Scalar := chooseAt 4 0 (comp snd fst) (token d)

theorem apply_value (net : Program 4008) (d : Nat) (t : Tape) (h : Six.fits d t)
    (i : Instruction 4008) :
    let w := i.toWords net.fits
    Scalar.value (applyToken d) (Nat.pair (Nat.pair w.1.val w.2.val) (cells d t)) =
      Six.observe d (Six.clip d (output net t i)) := by
  intro w
  have valid : w.2.val < 2^4 := by
    cases i with
    | halt b => cases b <;> simp [w, Instruction.toWords]
    | move s dir q =>
      have l := s.isLt
      cases dir <;> simp only [w, Instruction.toWords, Fin.val_castLE] <;> omega
  rw [applyToken, chooseAt_value _ _ _ _ _ (Nat.zero_le _)
    (by simpa only [comp, fst, snd, Nat.unpair_pair, Nat.zero_add] using valid)]
  simp only [comp, fst, snd, Nat.unpair_pair]
  cases i with
  | halt b =>
    cases b <;> simp [w, Instruction.toWords, token, output, Six.observe, Six.clip, Six.frame, cells,
      pair, comp, fst, snd, lit]
  | move s dir q =>
    have hi := s.isLt
    cases dir <;> simp only [w, Instruction.toWords, Fin.val_castLE, token]
    · rw [ite_eq_left (by omega), ite_eq_left hi, show (⟨s.val%4,_⟩ : Fin 4) = s from
        Fin.ext (Nat.mod_eq_of_lt hi)]
      exact move_value net d t h s .stay q _
    · rw [ite_eq_left (by omega), ite_eq_right (by omega), ite_eq_left (by omega),
        show (⟨(4+s.val)%4,_⟩ : Fin 4) = s from Fin.ext (by change (4+s.val)%4 = s.val; omega)]
      exact move_value net d t h s .left q _
    · rw [ite_eq_left (by omega), ite_eq_right (by omega), ite_eq_right (by omega),
        show (⟨(8+s.val)%4,_⟩ : Fin 4) = s from Fin.ext (by change (8+s.val)%4 = s.val; omega)]
      exact move_value net d t h s .right q _

#print axioms apply_value
end D5.S0.Rewriting.P4Radix.Checker
