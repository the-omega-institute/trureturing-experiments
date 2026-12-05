namespace Cycle19

-- Compare signed integers through the axiom-free decidable order in Init.
local instance : BEq Int := ⟨fun a b => decide (a ≤ b) && decide (b ≤ a)⟩

structure Matrix where
  a : Int
  b : Int
  c : Int
  d : Int
  deriving BEq

def identity : Matrix := ⟨1, 0, 0, 1⟩
def golden : Matrix := ⟨1, 1, 1, 0⟩

def Matrix.mul (m n : Matrix) : Matrix :=
  ⟨m.a * n.a + m.b * n.c, m.a * n.b + m.b * n.d,
   m.c * n.a + m.d * n.c, m.c * n.b + m.d * n.d⟩

def Matrix.pow (m : Matrix) : Nat → Matrix
  | 0 => identity
  | n + 1 => (m.pow n).mul m

def Matrix.det (m : Matrix) : Int := m.a * m.d - m.b * m.c

def Matrix.fixedCoefficients (m : Matrix) : Int × Int × Int :=
  (m.c, m.d - m.a, -m.b)

def Matrix.delta (m : Matrix) : Int :=
  let (u, v, w) := m.fixedCoefficients
  v * v - 4 * u * w

def Matrix.isScalar (m : Matrix) : Bool :=
  m.b == 0 && m.c == 0 && m.a == m.d

def fibPair : Nat → Int × Int
  | 0 => (0, 1)
  | n + 1 =>
    let (a, b) := fibPair n
    (b, a + b)

def fib (n : Nat) : Int := (fibPair n).1
def sign (n : Nat) : Int := (-1 : Int) ^ n
def indices15 := List.range' 1 15

def fibonacciCheck : Bool :=
  indices15.all (fun n =>
    golden.pow n == ⟨fib (n + 1), fib n, fib n, fib (n - 1)⟩ &&
    fib (n + 1) * fib (n - 1) - fib n * fib n == sign n) &&
  (List.range 13).all (fun m => (List.range (m + 1)).all (fun n =>
    fib m * fib (n + 1) - fib (m + 1) * fib n == sign n * fib (m - n)))

inductive Fate where
  | empty | dead | collapse | elliptic | live
  deriving BEq

def alphabet : List Int := [-1, 0, 1]

def ternary : List Matrix :=
  alphabet.flatMap fun a =>
    alphabet.flatMap fun b =>
      alphabet.flatMap fun c =>
        alphabet.map fun d => ⟨a, b, c, d⟩

def square (z : Int) : Bool :=
  (List.range 4).any (fun n => z == (Int.ofNat n) ^ 2)

def Matrix.fate (m : Matrix) : Fate :=
  let (u, v, w) := m.fixedCoefficients
  if u == 0 && v == 0 then
    if w == 0 then .empty else .dead
  else if m.delta < 0 then .elliptic
  else if square m.delta then .collapse
  else .live

def Matrix.ellipticOrder (m : Matrix) : Nat :=
  if m.fate == .elliptic then
    if m.isScalar then 1
    else if (m.pow 2).isScalar then 2
    else if (m.pow 3).isScalar then 3
    else if (m.pow 4).isScalar then 4
    else 0
  else 0

def Matrix.representative (m : Matrix) : Bool :=
  ([m.a, m.b, m.c, m.d].find? (· != 0)) == some 1

def nondegenerate : List Matrix := ternary.filter (fun m => m.det != 0)
def projective : List Matrix := ternary.filter Matrix.representative

-- The final field is the expected matrix count. Order 0 denotes an inapplicable column.
def census : List (Fate × Int × Nat × Nat × Nat) :=
  [(.collapse, 0, 0, 0, 6), (.collapse, 0, 1, 0, 4),
   (.collapse, 1, 0, 0, 20), (.collapse, 4, 0, 0, 4), (.collapse, 4, 1, 0, 12),
   (.dead, 0, 0, 0, 2), (.dead, 0, 1, 0, 4),
   (.elliptic, -4, 1, 2, 2), (.elliptic, -4, 2, 4, 4), (.elliptic, -3, 1, 3, 8),
   (.empty, 0, 0, 0, 1), (.empty, 0, 1, 0, 2),
   (.live, 5, 1, 0, 8), (.live, 8, 2, 0, 4)]

def fates : List Fate := [.empty, .dead, .collapse, .elliptic, .live]

def ternaryCheck : Bool :=
  ternary.length == 81 &&
  nondegenerate.length == 48 &&
  projective.length == 40 &&
  (projective.filter (fun m => m.det != 0)).length == 24 &&
  fates.map (fun fate => (ternary.filter (fun m => m.fate == fate)).length) ==
    [3, 6, 46, 14, 12] &&
  fates.map (fun fate => (nondegenerate.filter (fun m => m.fate == fate)).length) ==
    [2, 4, 16, 14, 12] &&
  census.all (fun (fate, delta, absDet, order, count) =>
    let inBucket := fun m : Matrix =>
      m.fate == fate && m.delta == delta && m.det.natAbs == absDet && m.ellipticOrder == order
    (ternary.filter inBucket).length == count &&
    (projective.filter inBucket).length == count / 2) &&
  ternary.all (fun m =>
    ((m.det.natAbs == 1 && decide (m.delta > 0) && !square m.delta) == (m.delta == 5)) &&
    (m.fate != .elliptic || [2, 3, 4].contains m.ellipticOrder))

def goldenNorm (p q : Int) : Int := p * p - p * q - q * q

def normCheck : Bool :=
  (List.range' 1 60).all (fun q => (List.range (2 * q + 1)).all (fun p =>
    decide ((goldenNorm (Int.ofNat p) (Int.ofNat q)).natAbs ≥ 1))) &&
  indices15.all (fun n => goldenNorm (fib (n + 1)) (fib n) == sign n)

-- Coefficients are listed from lowest to highest degree.
def polyAdd : List Int → List Int → List Int
  | [], ys => ys
  | xs, [] => xs
  | a :: xs, b :: ys => (a + b) :: polyAdd xs ys

def polyScale (a : Int) (xs : List Int) : List Int := xs.map (a * ·)

def polyMul : List Int → List Int → List Int
  | [], _ => []
  | [a], ys => polyScale a ys
  | a :: x :: xs, ys => polyAdd (polyScale a ys) (0 :: polyMul (x :: xs) ys)

def polySquare (xs : List Int) : List Int := polyMul xs xs

def polynomialCheck : Bool :=
  let t5 : List Int := [0, 5, 0, -20, 0, 16]
  let u4 : List Int := [1, 0, -12, 0, 16]
  let minus : List Int := [-1, -2, 4]
  let plus : List Int := [-1, 2, 4]
  let xSquared : List Int := [1, -1]
  polyAdd t5 [1] == polyMul [1, 1] (polySquare minus) &&
  polyAdd t5 [-1] == polyMul [-1, 1] (polySquare plus) &&
  u4 == polyMul minus plus &&
  polyAdd [1] (polyScale (-1) (polySquare t5)) == polyMul [1, 0, -1] (polySquare u4) &&
  polyAdd (polyAdd (polyScale 16 (polySquare xSquared)) (polyScale (-12) xSquared)) [1] ==
    [5, -20, 16]

theorem _root_.cycle19_golden_self_reference_check :
    fibonacciCheck && ternaryCheck && normCheck && polynomialCheck := by decide +kernel

end Cycle19

#print axioms cycle19_golden_self_reference_check
