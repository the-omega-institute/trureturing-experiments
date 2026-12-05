set_option autoImplicit false
set_option maxRecDepth 8192
set_option maxHeartbeats 0

namespace Cycle22

abbrev Census := Nat × Nat × Nat
abbrev IntMatrix := List (List Int)
abbrev Gaussian := Int × Int
abbrev Matrix := List (List Gaussian)

local instance : BEq Int where
  beq a b := decide (a = b)

def entry {α : Type} [Inhabited α] (items : List α) (i : Nat) : α :=
  match items, i with
  | [], _ => default
  | x :: _, 0 => x
  | _ :: rest, i+1 => entry rest i

def indices (n : Nat) : List Nat := List.range n

def square (x : Int) : Int := x * x

def bellNumerators (n x y z : Int) : List Int :=
  [n + x - y + z, n - x + y + z, n + x + y - z, n - x - y - z]

def intervalSize (lo hi : Int) : Nat := (hi - lo + 1).toNat

def clippedSize (lo hi bound : Int) : Nat :=
  intervalSize (max lo (-bound)) (min hi bound)

-- The four Bell inequalities give a single integer interval for z.
-- The octahedron and CHSH inequalities further clip this interval symmetrically.
def census (denominator : Nat) : Census :=
  let n : Int := denominator
  (indices (denominator + 1)).foldl (fun totals xIndex =>
    let x := Int.ofNat xIndex
    (indices (xIndex + 1)).foldl (fun (separable, localCount, violating) yIndex =>
      let y := Int.ofNat yIndex
      -- Either sign flip on x or y can be accompanied by a z flip.
      let weight := (if x == 0 then 1 else 2) * (if y == 0 then 1 else 2) *
        (if x == y then 1 else 2)
      let lo := max (-n - x + y) (-n + x - y)
      let hi := min (n + x + y) (n - x - y)
      let sep := clippedSize lo hi (n - (x.natAbs : Int) - (y.natAbs : Int))
      let localWithSep := if square x + square y > square n then 0 else
        clippedSize lo hi (Int.ofNat (Nat.sqrt (square n - max (square x) (square y)).toNat))
      (separable + weight * sep, localCount + weight * (localWithSep - sep),
        violating + weight * (intervalSize lo hi - localWithSep))) totals) (0, 0, 0)

def censusWithTotal (n : Nat) : Nat × Nat × Nat × Nat :=
  let (separable, localCount, violating) := census n
  (separable + localCount + violating, separable, localCount, violating)

def getInt (matrix : IntMatrix) (r c : Nat) : Int :=
  entry (entry matrix r) c

def buildInt (rows cols : Nat) (entry : Nat → Nat → Int) : IntMatrix :=
  (indices rows).map fun r => (indices cols).map (entry r)

def trace (matrix : IntMatrix) : Int :=
  ((indices matrix.length).map fun i => getInt matrix i i).sum

def multiply (a b : IntMatrix) : IntMatrix :=
  let inner := b.length
  buildInt a.length (entry b 0).length fun r c =>
    ((indices inner).map fun k => getInt a r k * getInt b k c).sum

def transposeFirstQubit (matrix : IntMatrix) : IntMatrix :=
  buildInt 4 4 fun r c => getInt matrix (2 * (c / 2) + r % 2) (2 * (r / 2) + c % 2)

-- This real matrix is 4 rho in the computational basis when n = 1.
def bellMatrix (n x y z : Int) : IntMatrix :=
  [[n + z, 0, 0, x - y], [0, n - z, x + y, 0],
   [0, x + y, n - z, 0], [x - y, 0, 0, n + z]]

def bellBasis : IntMatrix :=
  [[1, 1, 0, 0], [0, 0, 1, 1], [0, 0, 1, -1], [1, -1, 0, 0]]

def bellIdentity (coefficient : Int × Int × Int × Int) : Bool :=
  let (n, x, y, z) := coefficient
  let matrix := bellMatrix n x y z
  let eigs := bellNumerators n x y z
  let reflects := bellNumerators n x (-y) z
  multiply matrix bellBasis ==
      buildInt 4 4 (fun r c => getInt bellBasis r c * entry eigs c) &&
    transposeFirstQubit matrix == bellMatrix n x (-y) z &&
    reflects == (eigs.reverse.map (2*n - ·))

def polynomialCoefficientsCheck : Bool :=
  -- Each expression is homogeneous linear in n, x, y, z.
  [(1,0,0,0), (0,1,0,0), (0,0,1,0), (0,0,0,1)].all bellIdentity

def wernerCheck : Bool :=
  -- The four numerators of 4 q rho and 4 q rho^TA along the line p = a/q.
  let check := fun (a, q, entangled, violating) =>
    let spectrum := bellNumerators q (-a) (-a) (-a)
    let pt := bellNumerators q (-a) a (-a)
    spectrum == [q-a, q-a, q-a, q+3*a] &&
    pt == [q-3*a, q+a, q+a, q+a] &&
    (decide (3*a > q) == entangled) &&
    (decide (2*a*a > q*q) == violating)
  ([(1,3,false,false), (1,2,true,false), (7,10,true,false), (5,7,true,true)] :
      List (Int × Int × Bool × Bool)).all check &&
    2 * (7 : Int)^2 == 98 && (10 : Int)^2 == 100 &&
    2 * (5 : Int)^2 == 50 && (7 : Int)^2 == 49

def determinantAux (size : Nat) (matrix : IntMatrix) : Int :=
  match size, matrix with
  | 0, _ => 1
  | size+1, row :: rows =>
    ((indices row.length).map fun i =>
      let sign : Int := if i % 2 == 0 then 1 else -1
      sign * entry row i * determinantAux size (rows.map fun entries => entries.eraseIdx i)).sum
  | _+1, [] => 0

def determinant (matrix : IntMatrix) : Int :=
  determinantAux matrix.length matrix

def principalMinors (matrix : IntMatrix) : List Int :=
  let n := matrix.length
  let subsets := (indices (2^n)).map fun mask =>
    (indices n).filter fun i => (mask / 2^i) % 2 == 1
  (indices (n+1)).map fun degree =>
    ((subsets.filter (fun subset => subset.length == degree)).map fun subset =>
      determinant (subset.map fun r => subset.map fun c => getInt matrix r c)).sum

def spectrumMinors (eigenvalues : List Int) : List Int :=
  let n := eigenvalues.length
  let subsets := (indices (2^n)).map fun mask =>
    (indices n).filter fun i => (mask / 2^i) % 2 == 1
  (indices (n+1)).map fun degree =>
    ((subsets.filter (fun subset => subset.length == degree)).map fun subset =>
      (subset.map fun i => entry eigenvalues i).prod).sum

def pureMatrix (a b : Int) : IntMatrix :=
  [[a*a, 0, 0, a*b], [0, 0, 0, 0], [0, 0, 0, 0], [a*b, 0, 0, b*b]]

def pureCheck (pair : Int × Int) : Bool :=
  let (a, b) := pair
  let den := a*a+b*b
  let rho := pureMatrix a b
  let pt := transposeFirstQubit rho
  let localNumerator := getInt rho 0 0 + getInt rho 1 1 - getInt rho 2 2 - getInt rho 3 3
  let concurrenceNumerator := 2 * a * b
  let xx := getInt rho 0 3 + getInt rho 1 2 + getInt rho 2 1 + getInt rho 3 0
  let yy := -getInt rho 0 3 + getInt rho 1 2 + getInt rho 2 1 - getInt rho 3 0
  let zz := getInt rho 0 0 - getInt rho 1 1 - getInt rho 2 2 + getInt rho 3 3
  trace rho == den &&
    trace (multiply rho rho) == square den &&
    determinant rho == 0 &&
    principalMinors pt == spectrumMinors [a*a, b*b, a*b, -a*b] &&
    localNumerator == a*a-b*b &&
    xx == concurrenceNumerator && yy == -concurrenceNumerator && zz == den &&
    square localNumerator + square concurrenceNumerator == square den &&
    square xx + square yy + square zz == square den + 2 * square concurrenceNumerator

def zadd (a b : Gaussian) : Gaussian := (a.1+b.1, a.2+b.2)
def zsub (a b : Gaussian) : Gaussian := (a.1-b.1, a.2-b.2)
def zmul (a b : Gaussian) : Gaussian := (a.1*b.1-a.2*b.2, a.1*b.2+a.2*b.1)
def zconj (a : Gaussian) : Gaussian := (a.1, -a.2)

def toGaussian (a : IntMatrix) : Matrix :=
  a.map fun row => row.map fun x => (x, 0)

def mr (a : Matrix) : Nat := a.length
def mc (a : Matrix) : Nat := (entry a 0).length
def atEntry (a : Matrix) (r c : Nat) : Gaussian := entry (entry a r) c

def build (rows cols : Nat) (entry : Nat → Nat → Gaussian) : Matrix :=
  (indices rows).map fun r => (indices cols).map (entry r)

def add (a b : Matrix) : Matrix := List.zipWith (List.zipWith zadd) a b
def transpose (a : Matrix) : Matrix := build (mc a) (mr a) (fun r c => atEntry a c r)
def adjoint (a : Matrix) : Matrix := (transpose a).map fun row => row.map zconj
def hcat (a b : Matrix) : Matrix := List.zipWith (· ++ ·) a b

def kron (a b : Matrix) : Matrix :=
  build (mr a * mr b) (mc a * mc b) fun r c =>
    zmul (atEntry a (r / mr b) (c / mc b)) (atEntry b (r % mr b) (c % mc b))

def sumTerms (terms : List (Matrix × Matrix)) : Matrix :=
  match terms with
  | [] => []
  | (a, b) :: remaining =>
    remaining.foldl (fun acc (left, right) => add acc (kron left right)) (kron a b)

def partialTransform (op : Matrix → Matrix) (terms : List (Matrix × Matrix)) : Matrix :=
  sumTerms (terms.map fun (a, b) => (op a, b))

-- Multiplication by a nonzero Gaussian pivot is invertible over Q(i).
-- Eliminate the pivot column without division, then recurse on the remaining columns.
def pivotStep (column : Nat) (matrix : Matrix) : Option Matrix :=
  match matrix.findIdx? (fun row => entry row column != (0, 0)) with
  | none => none
  | some i =>
    let pivot := entry matrix i
    let remaining := matrix.eraseIdx i
    some (remaining.map fun row =>
      List.zipWith (fun x y => zsub (zmul (entry pivot column) x) (zmul (entry row column) y)) row pivot)

def rank (matrix : Matrix) : Nat :=
  ((indices (mc matrix)).foldl (fun (current, pivots) column =>
    match pivotStep column current with
    | none => (current, pivots)
    | some eliminated => (eliminated, pivots + 1)) (matrix, 0)).2

def flattenedPairRank (a b : Matrix) : Nat :=
  rank (hcat (a.flatten.map fun x => [x]) (b.flatten.map fun x => [x]))

def pairCheck (a₁ a₂ b₁ b₂ : Matrix)
    (expected : List Nat) (lhs rhs : Bool) : Bool :=
  let terms := [(a₁, b₁), (a₂, b₂)]
  let va := rank (a₁ ++ a₂)
  let ha := rank (hcat a₁ a₂)
  let vb := rank (b₁ ++ b₂)
  let hb := rank (hcat b₁ b₂)
  let original := rank (sumTerms terms)
  let pt := rank (partialTransform transpose terms)
  [va, ha, vb, hb, original, pt, rank (partialTransform adjoint terms),
      flattenedPairRank a₁ a₂, flattenedPairRank b₁ b₂] == expected &&
    (pt == 2*original) == lhs &&
    (((va == 2*ha && vb == 2*hb) || (ha == 2*va && hb == 2*vb)) == rhs)

def rankWitnesses : Bool :=
  let col₁ := toGaussian [[1], [0]]
  let col₂ := toGaussian [[0], [1]]
  let row₁ := transpose col₁
  let row₂ := transpose col₂
  let high₁ := toGaussian [[1,0], [0,1], [0,0], [0,0]]
  let high₂ := toGaussian [[0,0], [0,0], [1,0], [0,1]]
  let twice := toGaussian [[2], [0]]
  let negTwice := toGaussian [[-2], [0]]
  let id₂ := toGaussian [[1,0], [0,1]]
  let diagonal : Gaussian → Gaussian → Matrix := fun a b => [[a,(0,0)],[(0,0),b]]
  let sparse := diagonal (0,1) (0,0)
  let a₂ := diagonal (0,1) (0,2)
  let b₁ := diagonal (1,0) (2,0)
  let b₂ := diagonal (0,1) (0,1)
  pairCheck col₁ col₂ col₁ col₂ [1,2,1,2,1,2,2,2,2] true true &&
    pairCheck high₁ high₂ high₁ high₂ [2,4,2,4,4,8,8,2,2] true true &&
    pairCheck row₁ row₂ row₁ row₂ [2,1,2,1,1,2,2,2,2] true true &&
    pairCheck col₁ col₂ row₁ row₂ [1,2,2,1,2,1,1,2,2] false false &&
    pairCheck col₁ twice col₁ col₂ [1,1,1,2,1,1,1,1,2] false false &&
    pairCheck col₁ twice col₁ negTwice [1,1,1,1,1,1,1,1,1] false false &&
    pairCheck twice col₁ col₁ negTwice [1,1,1,1,0,0,0,1,1] true false &&
    pairCheck id₂ sparse id₂ sparse [2,2,2,2,3,3,4,2,2] false false &&
    pairCheck id₂ a₂ b₁ b₂ [2,2,2,2,2,2,4,2,2] false false

def vectorRankCheck (k : Nat) : Bool :=
  let terms := (indices k).map fun i =>
    let e := build k 1 (fun r _ => if i == r then (1,0) else (0,0))
    (e, e)
  rank (sumTerms terms) == 1 && rank (partialTransform transpose terms) == k

def bellDensityTerms : List (Matrix × Matrix) :=
  ((indices 2).flatMap fun i => (indices 2).map fun j =>
    let e := build 2 2 (fun r c => if (r,c) == (i,j) then (1,0) else (0,0))
    (e, e))

def densityRankCheck : Bool :=
  let bell := sumTerms bellDensityTerms
  let bellPT := partialTransform transpose bellDensityTerms
  let check := fun (integerRows, original, pt) =>
    rank (toGaussian integerRows) == original &&
      rank (toGaussian (transposeFirstQubit integerRows)) == pt
  bell == toGaussian (pureMatrix 1 1) &&
    bellPT == toGaussian (transposeFirstQubit (pureMatrix 1 1)) &&
    ([(pureMatrix 1 1, 1, 4), (bellMatrix 3 (-1) (-1) (-1), 4, 3),
      (bellMatrix 2 (-1) (-1) (-1), 4, 4), (bellMatrix 1 0 0 1, 2, 2),
      (bellMatrix 1 0 0 0, 4, 4)] : List (IntMatrix × Nat × Nat)).all check

end Cycle22

theorem cycle22_bell_tetrahedron_pt_rank_check :
    Cycle22.censusWithTotal 12 = (5225, 2625, 1900, 700) ∧
    Cycle22.censusWithTotal 24 = (39249, 19649, 15416, 4184) ∧
    Cycle22.polynomialCoefficientsCheck = true ∧
    Cycle22.wernerCheck = true ∧
    [(1,0), (2,1), (3,2), (4,3), (1,1)].all Cycle22.pureCheck = true ∧
    Cycle22.rankWitnesses = true ∧
    Cycle22.vectorRankCheck 3 = true ∧
    Cycle22.densityRankCheck = true := by decide +kernel

#print axioms cycle22_bell_tetrahedron_pt_rank_check
