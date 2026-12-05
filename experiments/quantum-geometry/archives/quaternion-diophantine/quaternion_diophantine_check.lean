set_option maxRecDepth 12000
set_option maxHeartbeats 0

namespace Cycle17

-- Use structural decidable equality in the certificate.
local instance : BEq Int := ⟨fun x y => decide (x = y)⟩

def doubledCoordinates (odd : Bool) : List Int :=
  (List.range 13).map (fun k => Int.ofNat k - 6) |>.filter
    (fun x => (x % 2 == 1) == odd)

def pairSquares (xs : List Int) : List Int :=
  xs.flatMap (fun x => xs.map (fun y => x*x + y*y))

-- Pair convolution counts each ordered signed quadruple, with multiplicity.
def countSphere (xs : List Int) (n : Nat) : Nat :=
  let pairs := pairSquares xs
  pairs.foldl (fun total s => total + (pairs.countP (fun t => s+t == 4*(n : Int)))) 0

def divisors (n : Nat) : List Nat :=
  ((List.range n).map Nat.succ).filter (fun d => n % d == 0)

def jacobi (n : Nat) : Nat :=
  8 * ((divisors n).filter (fun d => d % 4 != 0)).sum

def hurwitzFormula (n : Nat) : Nat :=
  24 * ((divisors n).filter (fun d => d % 2 == 1)).sum

def sphereCheck : Bool :=
  let even := doubledCoordinates false
  let odd := doubledCoordinates true
  (List.range 12).all fun k =>
    let n := k+1
    let l := countSphere even n
    l == jacobi n && l + countSphere odd n == hurwitzFormula n

def traceCount (t : Int) : Nat :=
  let xs := if t % 2 == 0 then doubledCoordinates false else doubledCoordinates true
  xs.foldl (fun total x => total + (pairSquares xs).countP
    (fun s => t*t + x*x + s == 4)) 0

def parityCheck : Bool :=
  let residues : List Nat := [1, 3, 5, 7]
  residues.all fun x => residues.all fun y => residues.all fun z => residues.all fun w =>
    (x*x + y*y + z*z + w*w) % 8 == 4

-- All valuations below have nonzero inputs of absolute value less than 2^32.
def strip (p : Nat) (x : Int) : Nat → Nat × Int
  | 0 => (0, x)
  | fuel+1 =>
    if x == 0 || x % (p : Int) != 0 then (0, x)
    else
      let (e, u) := strip p (x / (p : Int)) fuel
      (e+1, u)

def paritySign (e : Int) : Int := if e % 2 == 0 then 1 else -1

def legendre (u : Int) (p : Nat) : Int :=
  if (u % (p : Int)) ^ ((p-1)/2) % (p : Int) == 1 then 1 else -1

-- Place 0 denotes the real place.
def hilbert (a b : Int) (p : Nat) : Int :=
  if p == 0 then (if a < 0 && b < 0 then -1 else 1)
  else
    let (m, u) := strip p a 32
    let (n, v) := strip p b 32
    if p == 2 then
      paritySign ((u-1)*(v-1)/4 + (m : Int)*((v*v-1)/8) + (n : Int)*((u*u-1)/8))
    else
      paritySign (((p : Int) - 1) / 2 * m * n) * legendre u p ^ n * legendre v p ^ m

def isPrime (p : Nat) : Bool :=
  p >= 2 && (List.range p).all (fun d => d < 2 || p % d != 0)

def symbolTable (a b : Int) : List (Nat × Int) :=
  let bound := (2*a*b).natAbs
  let primes := (List.range (bound+1)).filter (fun p => isPrime p && bound % p == 0)
  (0 :: primes).map (fun p => (p, hilbert a b p))

def ramified (a b : Int) : List Nat :=
  ((symbolTable a b).filter (fun row => row.2 == -1)).map Prod.fst

def hilbertCheck : Bool :=
  let rows : List (Int × Int × List (Nat × Int)) := [
    (-1, -1, [(0,-1), (2,-1)]),
    (-1, -3, [(0,-1), (2,1), (3,-1)]),
    (-2, -5, [(0,-1), (2,1), (5,-1)]),
    (2, 3, [(0,1), (2,-1), (3,-1)]),
    (2, 5, [(0,1), (2,-1), (5,-1)]),
    (3, 7, [(0,1), (2,-1), (3,1), (7,-1)]),
    (3, 5, [(0,1), (2,1), (3,-1), (5,-1)]),
    (5, 7, [(0,1), (2,1), (5,-1), (7,-1)]),
    (5, 13, [(0,1), (2,1), (5,-1), (13,-1)]),
    (2, 7, [(0,1), (2,1), (7,1)]),
    (3, 13, [(0,1), (2,1), (3,1), (13,1)]),
    (5, 11, [(0,1), (2,1), (5,1), (11,1)]),
    (2, 11, [(0,1), (2,-1), (11,-1)])]
  rows.all fun (a, b, expected) =>
    let actual := symbolTable a b
    actual == expected && ((actual.map Prod.snd).foldl (· * ·) 1 == 1)

def norm (a b w x y z : Int) : Int :=
  w*w - a*x*x - b*y*y + a*b*z*z

structure Mat where
  w : Int
  x : Int
  y : Int
  z : Int
  deriving BEq

def Mat.mul (a b : Mat) : Mat :=
  ⟨a.w*b.w+a.x*b.y, a.w*b.x+a.x*b.z, a.y*b.w+a.z*b.y, a.y*b.x+a.z*b.z⟩

def Mat.neg (a : Mat) : Mat := ⟨-a.w, -a.x, -a.y, -a.z⟩

def splitCheck (a b c : Int) : Bool :=
  let i : Mat := ⟨0, a, 1, 0⟩
  let j : Mat := ⟨c, -a, 1, -c⟩
  c != 0 && norm a b c 1 1 0 == 0 &&
    i.mul i == ⟨a, 0, 0, a⟩ && j.mul j == ⟨b, 0, 0, b⟩ && i.mul j == (j.mul i).neg

structure Pole where
  prime : Nat
  order : Nat
  x : Int
  y : Int
  z : Int
  traceNum : Int
  traceDen : Nat

def poleCheck (a b : Int) (bad : List Nat) (row : Pole) : Bool :=
  let n := norm a b 0 row.x row.y row.z
  let d := 1+n
  let num := 2*(1-n)
  let (vn, _) := strip row.prime num 32
  let (vd, _) := strip row.prime d 32
  d != 0 && num != 0 &&
    norm a b (1-n) (2*row.x) (2*row.y) (2*row.z) == d*d &&
    row.traceDen > 0 && Nat.gcd row.traceNum.natAbs row.traceDen == 1 &&
    num * (row.traceDen : Int) == row.traceNum * d &&
    bad.all (fun p => row.traceDen % p != 0) &&
    vd == vn+row.order

def poleTableCheck (a b : Int) (rows : List Pole) : Bool :=
  let bad := ramified a b
  let unramified := ([2,3,5,7,11] : List Nat).filter (fun p => !bad.contains p)
  let expected := unramified.flatMap (fun p => [1,2,3].map (fun k => (p, k)))
  rows.map (fun row => (row.prime, row.order)) == expected &&
    rows.all (poleCheck a b bad)

-- Each entry gives (prime, pole order, x, y, z, trace numerator, trace denominator).
def cayleyCheck : Bool :=
  poleTableCheck 2 3 [
    ⟨5, 1, 1, 0, 1, -6, 5⟩,
    ⟨5, 2, 0, 0, 2, -46, 25⟩,
    ⟨5, 3, 3, 6, 0, -254, 125⟩,
    ⟨7, 1, 0, 0, 1, -10, 7⟩,
    ⟨7, 2, 0, 4, 4, -94, 49⟩,
    ⟨7, 3, 5, 10, 1, -690, 343⟩,
    ⟨11, 1, 0, 1, 2, -20, 11⟩,
    ⟨11, 2, 3, 2, 5, -238, 121⟩,
    ⟨11, 3, 2, 2, 15, -2658, 1331⟩] &&
  poleTableCheck 2 5 [
    ⟨3, 1, 0, 1, 1, -4, 3⟩,
    ⟨3, 2, 1, 0, 1, -14, 9⟩,
    ⟨3, 3, 2, 2, 0, -58, 27⟩,
    ⟨7, 1, 0, 2, 2, -38, 21⟩,
    ⟨7, 2, 3, 3, 4, -96, 49⟩,
    ⟨7, 3, 3, 0, 6, -682, 343⟩,
    ⟨11, 1, 0, 0, 1, -18, 11⟩,
    ⟨11, 2, 5, 4, 5, -238, 121⟩,
    ⟨11, 3, 14, 14, 2, -2666, 1331⟩] &&
  poleTableCheck 3 5 [
    ⟨2, 1, 1, 1, 1, -3, 2⟩,
    ⟨2, 2, 0, 0, 1, -7, 4⟩,
    ⟨2, 3, 1, 3, 1, -17, 8⟩,
    ⟨7, 1, 1, 1, 0, -18, 7⟩,
    ⟨7, 2, 2, 0, 2, -94, 49⟩,
    ⟨7, 3, 3, 12, 2, -688, 343⟩,
    ⟨11, 1, 0, 1, 1, -18, 11⟩,
    ⟨11, 2, 2, 5, 1, -246, 121⟩,
    ⟨11, 3, 2, 4, 19, -2661, 1331⟩] &&
  poleTableCheck 3 7 [
    ⟨3, 1, 0, 1, 0, -8, 3⟩,
    ⟨3, 2, 1, 1, 0, -22, 9⟩,
    ⟨3, 3, 0, 2, 0, -58, 27⟩,
    ⟨5, 1, 0, 1, 1, -26, 15⟩,
    ⟨5, 2, 1, 1, 2, -146, 75⟩,
    ⟨5, 3, 0, 1, 6, -748, 375⟩,
    ⟨11, 1, 0, 0, 1, -20, 11⟩,
    ⟨11, 2, 1, 2, 6, -724, 363⟩,
    ⟨11, 3, 10, 3, 12, -2660, 1331⟩]

end Cycle17

open Cycle17 in
theorem cycle17_quaternion_diophantine_check :
    (sphereCheck && ([-2,-1,0,1,2].map traceCount == [1,8,6,8,1]) &&
      parityCheck && hilbertCheck &&
      splitCheck 2 7 3 && splitCheck 3 13 4 && splitCheck 5 11 4 &&
      cayleyCheck) = true := by decide +kernel

#print axioms cycle17_quaternion_diophantine_check
