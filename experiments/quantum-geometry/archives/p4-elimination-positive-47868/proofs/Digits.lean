import Input

set_option autoImplicit false
set_option exponentiation.threshold 4096
namespace D5.S0.Rewriting.P4Radix.Digits
open D5.S0.Computability.WordNetwork (Word)
open Nat.Partrec (Code)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg inc comp pair
  from D5.S0.Rewriting.TypedSKRunCode

/-- A fixed window of 2^d little-endian digits. Its level is part of
the program. The outer length is still needed for explicit blanks. -/
def block : Nat → (Nat → Nat) → Nat
  | 0, f => f 0
  | d+1, f => Nat.pair (block d f) (block d (fun i => f (2^d+i)))

def place (w : Nat) (f : Nat → Nat) : Nat → Nat
  | 0 => w
  | i+1 => f i

private theorem nextBlock (w : Nat) (f : Nat → Nat) (k : Nat) (h : 0 < k) :
    (fun i => place w f (k+i)) = place (f (k-1)) (fun i => f (k+i)) := by
  funext i
  cases i with
  | zero => cases k <;> first | omega | rfl
  | succ i => simp [place]

/-- Input (new digit, block). Output (shifted block, expelled digit).
The two calls are on disjoint halves. The low half's carry enters the high half. -/
private def slide : Nat → Scalar
  | 0 => arg
  | d+1 =>
    let lo := comp (slide d) (pair fst (comp fst snd))
    let hi := comp (slide d) (pair (comp snd fst) snd)
    let join := pair (pair (comp fst fst) (comp fst snd)) (comp snd snd)
    comp join (comp (pair fst hi) (pair lo (comp snd snd)))

private theorem slide_value (d w : Nat) (f : Nat → Nat) :
    Scalar.value (slide d) (Nat.pair w (block d f)) =
      Nat.pair (block d (place w f)) (f (2^d-1)) := by
  induction d generalizing w f with
  | zero => rfl
  | succ d ih =>
    simp only [slide, block, comp, pair, fst, snd, Nat.unpair_pair, ih]
    rw [nextBlock w f _ (by positivity), Nat.pow_succ]
    congr 2
    omega

private def read : Nat → Scalar
  | 0 => arg
  | d+1 => comp (read d) fst

private theorem read_value (d : Nat) (f : Nat → Nat) :
    Scalar.value (read d) (block d f) = f 0 := by
  induction d with
  | zero => rfl
  | succ d ih => simp only [read, block, comp, fst, Nat.unpair_pair, ih]

def digit (ws : List Word) (i : Nat) : Nat := (ws[i]?.getD 0).val
def pack (d : Nat) (ws : List Word) : Nat := Nat.pair ws.length (block d (digit ws))

def popHead (d : Nat) : Code := Scalar.code (comp (read d) snd)
def push (d : Nat) : Code :=
  Scalar.code (pair (comp inc (comp fst snd))
    (comp fst (comp (slide d) (pair fst (comp snd snd)))))

theorem head_exact (d : Nat) (ws : List Word) :
    (popHead d).eval (pack d ws) = Part.some (ws.headD 0).val := by
  rw [popHead, Scalar.correct]
  simp only [pack, comp, snd, Nat.unpair_pair, read_value]
  cases ws <;> rfl

theorem push_exact (d : Nat) (w : Word) (ws : List Word) :
    (push d).eval (Nat.pair w.val (pack d ws)) = Part.some (pack d (w :: ws)) := by
  have shift : place w.val (digit ws) = digit (w::ws) := by
    funext i
    cases i <;> rfl
  rw [push, Scalar.correct]
  simp only [pack, pair, comp, inc, fst, snd, Nat.unpair_pair, slide_value, shift, List.length_cons]

private theorem block_eq {d : Nat} {f g : Nat → Nat} (h : block d f = block d g)
    {i : Nat} (hi : i < 2^d) : f i = g i := by
  induction d generalizing i f g with
  | zero =>
    have : i = 0 := by simpa using hi
    subst i
    exact h
  | succ d ih =>
    simp only [block, Nat.pair_eq_pair] at h
    rw [Nat.pow_succ] at hi
    by_cases low : i < 2^d
    · exact ih h.1 low
    · have eq := ih h.2 (show i - 2^d < 2^d by omega)
      simpa only [Nat.add_sub_of_le (Nat.le_of_not_gt low)] using eq

theorem pack_inj {d : Nat} {xs ys : List Word} (hx : xs.length ≤ 2^d)
    (eq : pack d xs = pack d ys) : xs = ys := by
  simp only [pack, Nat.pair_eq_pair] at eq
  apply List.ext_getElem eq.1
  intro i x y
  have v := block_eq eq.2 (show i < 2^d by omega)
  apply Fin.ext
  simpa only [digit, List.getElem?_eq_getElem x, List.getElem?_eq_getElem y, Option.getD_some] using v

private theorem bound (d : Nat) (f : Nat → Nat) (h : ∀ i, f i < 4096) :
    block d f < 4096 ^ (2^d) := by
  induction d generalizing f with
  | zero => simpa [block] using h 0
  | succ d ih =>
    rw [block, Nat.pow_succ 2, pow_mul]
    apply (Nat.pair_lt_max_add_one_sq _ _).trans_le
    exact Nat.pow_le_pow_left
      (Nat.succ_le_of_lt (max_lt (ih f h) (ih _ (fun i => h _)))) 2

theorem block_bound (d : Nat) (ws : List Word) :
    block d (digit ws) < 4096 ^ (2^d) :=
  bound d _ (fun i => (ws[i]?.getD 0).isLt)

theorem pack_bound (ws : List Word) (h : ws.length ≤ 64) : pack 6 ws < 2^1536 := by
  have lt : ws.length < 4096 ^ (2^6) := h.trans_lt (by decide)
  apply (Nat.pair_lt_max_add_one_sq _ _).trans_le
  exact (Nat.pow_le_pow_left (Nat.succ_le_of_lt (max_lt lt (block_bound 6 ws))) 2).trans
    (by rw [← pow_mul, show 4096 = 2^12 by rfl, ← pow_mul]; exact le_rfl)

theorem push_input_bound (w : Word) (ws : List Word) (h : ws.length ≤ 64) :
    Nat.pair w.val (pack 6 ws) < 2^3072 := by
  have lt : w.val < 2^1536 := w.isLt.trans (show 2^12 < 2^1536 from Nat.pow_lt_pow_right (by decide : 1 < 2) (by decide : 12 < 1536))
  apply (Nat.pair_lt_max_add_one_sq _ _).trans_le
  exact (Nat.pow_le_pow_left (Nat.succ_le_of_lt (max_lt lt (pack_bound ws h))) 2).trans
    (by rw [← pow_mul])

#print axioms head_exact
#print axioms push_exact
#print axioms pack_inj
#print axioms push_input_bound
end D5.S0.Rewriting.P4Radix.Digits
