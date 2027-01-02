import Joint
import D5.S0.Rewriting.TypedSKExecutableAcceptance
set_option autoImplicit false
namespace D5.S0.Rewriting.P4Radix.Checker
open D5.S0.Computability.WordNetwork
open TypedSKExecutableAcceptance (checkingTarget)
open Nat.Partrec (Code)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit comp pair
  dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value from PairBoundaryCode

def p : Program 4008 := checkingTarget.program


/-- Build literals using the original pairing shells, so a state number
does not require a unary constant with thousands of successors. -/
private def small (n : Nat) : Scalar := pair (lit n.unpair.1) (lit n.unpair.2)
private def constant (n : Nat) : Scalar := pair (small n.unpair.1) (small n.unpair.2)
private theorem constant_value (n x : Nat) : Scalar.value (constant n) x = n := by
  simp only [constant, small, pair, lit, Nat.pair_unpair]

/-- A branch compares the original index with its interval midpoint.
Both children receive the same input and neither subtracts the index. -/
def chooseAt : Nat → Nat → Scalar → (Nat → Scalar) → Scalar
  | 0, offset, _, get => get offset
  | d+1, offset, idx, get =>
    let mid := offset + 2^d
    dispatch (comp lessFlag (pair idx (constant mid)))
      (chooseAt d mid idx get) (chooseAt d offset idx get)

theorem chooseAt_value (d offset : Nat) (idx : Scalar) (get : Nat → Scalar) (x : Nat)
    (low : offset ≤ Scalar.value idx x) (high : Scalar.value idx x < offset + 2^d) :
    Scalar.value (chooseAt d offset idx get) x = Scalar.value (get (Scalar.value idx x)) x := by
  induction d generalizing offset with
  | zero =>
    have eq : offset = Scalar.value idx x := by simp at high; omega
    rw [chooseAt, eq]
  | succ d ih =>
    rw [Nat.pow_succ] at high
    simp only [chooseAt, dispatch_value, comp, pair, constant_value, lessFlag_value]
    by_cases h : Scalar.value idx x < offset + 2^d
    · simp only [h, ite_true, one_ne_zero, ite_false]
      exact ih offset low h
    · simp only [h, ite_false, eq_self, ite_true]
      exact ih _ (by omega) (by omega)

private def entry (rom : Vector (Vector (Word × Word) 4) 4008) (q s : Nat) : Scalar :=
  if hq : q < 4008 then
    if hs : s < 4 then
      let w := rom[q][s]
      pair (constant w.1.val) (lit w.2.val)
    else lit 0
  else lit 0

def lookupTable (rom : Vector (Vector (Word × Word) 4) 4008) : Scalar :=
  chooseAt 12 0 fst (fun q => chooseAt 2 0 snd (entry rom q))

def lookup (p : Program 4008) : Scalar := lookupTable p.wordTable

theorem lookup_value (p : Program 4008) (q : Fin 4008) (s : Fin 4) :
    Scalar.value (lookup p) (Nat.pair q.val s.val) =
      Nat.pair (p.wordTable[q.val][s.val]).1.val (p.wordTable[q.val][s.val]).2.val := by
  have qh : q.val < 2^12 := q.isLt.trans_le p.fits
  rw [lookup, lookupTable, chooseAt_value 12 0 fst _ (Nat.pair q.val s.val) (Nat.zero_le _)
    (by simpa [fst] using qh)]
  simp only [fst, Nat.unpair_pair]
  rw [chooseAt_value 2 0 snd _ (Nat.pair q.val s.val) (Nat.zero_le _) (by simp [snd])]
  simp only [snd, Nat.unpair_pair, entry, dite_eq_left q.isLt, dite_eq_left s.isLt, pair, lit, constant_value]

def readROM : Code := Scalar.code (lookup p)

theorem read_exact (q : Fin 4008) (s : Fin 4) :
    readROM.eval (Nat.pair q.val s.val) =
      Part.some (Nat.pair (p.wordTable[q.val][s.val]).1.val (p.wordTable[q.val][s.val]).2.val) := by
  rw [readROM, Scalar.correct, lookup_value]

#print axioms read_exact
end D5.S0.Rewriting.P4Radix.Checker
