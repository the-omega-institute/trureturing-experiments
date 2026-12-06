/- Finite arithmetic companion to the open-boundary density and quotient
   definitions. Cores reconstructed over ℚ(i) use a common denominator. -/

namespace Cycle23
set_option maxRecDepth 4096
set_option maxHeartbeats 0

structure G where
  re : Int
  im : Int

def intBeq (a b : Int) : Bool :=
  match a with
  | .ofNat m => match b with
    | .ofNat n => m == n
    | .negSucc _ => false
  | .negSucc m => match b with
    | .ofNat _ => false
    | .negSucc n => m == n

instance : BEq G := ⟨fun a b => intBeq a.re b.re && intBeq a.im b.im⟩

def gi (a : Int) : G := ⟨a, 0⟩
instance : OfNat G n := ⟨gi n⟩
instance : Add G := ⟨fun a b => ⟨a.re + b.re, a.im + b.im⟩⟩
instance : Neg G := ⟨fun a => ⟨-a.re, -a.im⟩⟩
instance : Sub G := ⟨fun a b => a + -b⟩
instance : Mul G := ⟨fun a b => ⟨a.re*b.re - a.im*b.im, a.re*b.im + a.im*b.re⟩⟩
def conj (a : G) : G := ⟨a.re, -a.im⟩

def getOr {α : Type} (fallback : α) : List α → Nat → α
  | [], _ => fallback
  | x :: _, 0 => x
  | _ :: xs, j+1 => getOr fallback xs j

def listBeq {α : Type} [BEq α] : List α → List α → Bool
  | [], bs => bs.isEmpty
  | a :: as, bs =>
    match bs with
    | [] => false
    | b :: rest => (a == b) && listBeq as rest
termination_by structural as _ => as
local instance (priority := 2000) {α : Type} [BEq α] : BEq (List α) := ⟨listBeq⟩

abbrev Mat := List (List G)
def atM (m : Mat) (i j : Nat) : G := getOr 0 (getOr [] m i) j
def build (r c : Nat) (f : Nat → Nat → G) : Mat :=
  (List.range r).map fun i => (List.range c).map (f i)
def integerMat (m : List (List Int)) : Mat := m.map (List.map gi)
def sumG (l : List G) : G := l.foldl (· + ·) 0
def prodG (l : List G) : G := l.foldl (· * ·) 1
def scale (z : G) (m : Mat) : Mat := m.map (List.map (z * ·))
def star (m : Mat) : Mat :=
  build (getOr [] m 0).length m.length fun i j => conj (atM m j i)
def mul (a b : Mat) : Mat := build a.length (getOr [] b 0).length fun i j =>
  sumG ((List.range b.length).map fun k => atM a i k * atM b k j)
def add (a b : Mat) : Mat :=
  build a.length (getOr [] a 0).length fun i j => atM a i j + atM b i j
def eye (n : Nat) : Mat := build n n fun i j => if i == j then 1 else 0
def select (m : Mat) (rs cs : List Nat) : Mat :=
  rs.map fun i => cs.map (atM m i)
def det : (n : Nat) → Mat → G
  | 0, _ => 1
  | n+1, m =>
    let is := List.range (n+1)
    sumG (is.map fun j =>
      (if j % 2 == 0 then 1 else -1) * atM m 0 j *
        det n (select m (is.drop 1) (is.filter (· != j))))
def adj2 (m : Mat) : Mat :=
  [[atM m 1 1, -atM m 0 1], [-atM m 1 0, atM m 0 0]]

def choose : Nat → List Nat → List (List Nat)
  | 0, _ => [[]]
  | _+1, [] => []
  | k+1, x :: xs => (choose k xs).map (x :: ·) ++ choose (k+1) xs
termination_by structural _ xs => xs

def rankFour (m : Mat) : Nat :=
  ([4, 3, 2, 1].find? fun k =>
    let subsets := choose k (List.range 4)
    subsets.any fun r => subsets.any fun c => !(det k (select m r c) == 0)).getD 0

abbrev Core := Mat × Mat
def original : Core := (integerMat [[1,2],[3,4]], integerMat [[5,6],[7,8]])
def cluster : Core := (integerMat [[1,1],[0,0]], integerMat [[0,0],[1,-1]])
def diagonal : Core := (eye 2, integerMat [[1,0],[0,2]])
def ghz : Core := (integerMat [[1,0],[0,0]], integerMat [[0,0],[0,1]])
def l0 : Mat := [[1,0]]
def r0 : Mat := [[1],[2]]
def pick (a : Core) (i : Nat) : Mat := if i == 0 then a.1 else a.2
def transfer (a : Core) (x : Mat) : Mat :=
  add (mul (mul a.1 x) (star a.1)) (mul (mul a.2 x) (star a.2))
def dual (a : Core) (x : Mat) : Mat := transfer (star a.1, star a.2) x
def superop (f : Mat → Mat) : Mat := build 4 4 fun i j =>
  atM (f (build 2 2 fun a b => if a*2+b == j then 1 else 0)) (i/2) (i%2)
def spanning (a : Core) : Mat := build 4 4 fun i j =>
  atM (mul (pick a (j/2)) (pick a (j%2))) (i/2) (i%2)

def bits (n w : Nat) : List Nat :=
  (List.range n).map fun i => (w / 2^(n - 1 - i)) % 2
def word (a : Core) (n w : Nat) : Mat :=
  (bits n w).foldl (fun x i => mul x (pick a i)) (eye 2)
def psi (a : Core) (l r : Mat) : List G :=
  (List.range 32).map fun w => atM (mul (mul l (word a 5 w)) r) 0 0
def density (p k q : Nat) (state : List G) : Mat :=
  let col := build (2^k) (2^(p+q)) fun u ab =>
    let i := ((ab / 2^q)*2^k + u)*2^q + ab % 2^q
    getOr 0 state i
  mul col (star col)
def overlap (first second : List G) : G :=
  sumG (List.zipWith (fun a b => conj a * b) first second)

def evalChart (t : List G) : G × G × G × G × Core :=
  let x := fun i => getOr 0 t i
  let k := [[x 0, x 1, -(x 0)], [x 2, x 3, -(x 1)], [x 4, x 5, -(x 2)]]
  let delta := det 3 k
  let rhs := [x 4, x 5, x 6]
  let cramer := det 3 (build 3 3 fun i j => if j == 2 then getOr 0 rhs i else atM k i j)
  let b := build 2 2 fun i j => cramer * x (2*i+j) + delta * x (4+2*i+j)
  let t0 := [[x 0, x 1], [x 4, x 5]]
  let t1 := [[x 2, x 3], [x 6, x 7]]
  let num0 := mul t0 (adj2 b)
  let num1 := mul t1 (adj2 b)
  let db := det 2 b
  let chartPoly := prodG [delta, db, det 2 (add num0 num1),
    x 0 * x 5 - x 1 * x 4, x 0 * x 3 - x 1 * x 2]
  (delta, chartPoly, db, cramer, (scale delta num0, scale delta num1))

def baseState := psi original l0 r0
def prefixDensity := density 0 3 2 baseState
def interior := density 1 3 1 baseState
def firstColumn (m : Mat) : List G := m.map fun row => getOr 0 row 0
def obsChart (m : Mat) : Bool :=
  let (_, value, denom, _, numer) := evalChart (firstColumn m)
  !(value == 0) && !(denom == 0) && !(det 4 (superop (transfer numer)) == 0)

def canonicalTwice : Core := (integerMat [[2,1],[8,3]], integerMat [[-1,4],[-3,14]])
def pos (x : Mat) : Bool := (star x == x) && decide (0 < (atM x 0 0).re) &&
  decide (0 < (det 2 x).re)
def iterate (f : Mat → Mat) (x : Mat) : Nat → Mat
  | 0 => x
  | n+1 => f (iterate f x n)
def sylvester (a : Core) (l r : Mat) : Bool :=
  [1, 2, 3, 4, 5].all fun k =>
    pos (iterate (dual a) (mul (star l) l) k) &&
      pos (iterate (transfer a) (mul r (star r)) k)

def hermDim (k : Nat) : Nat := (2^k)^2 - (2^k - 2)^2

def rankChecks : Bool :=
  let cores := [original, cluster, diagonal, ghz]
  let p := cores.map spanning
  let e := cores.map fun a => superop (transfer a)
  let d := cores.map fun a => superop (dual a)
  p.map rankFour == [4,4,2,2] && e.map rankFour == [4,2,4,2] &&
    p.map (det 4) == [16384,-4,0,0] && e.map (det 4) == [256,0,90,0] &&
    d == e.map star && d.map (det 4) == [256,0,90,0]

def canonicalChecks : Bool :=
  let (delta, value, denom, leftNum, numer) := evalChart (firstColumn prefixDensity)
  let g := integerMat [[1,2],[5,6]]
  let l := integerMat [[-3,1]]
  let r := integerMat [[80],[272]]
  delta == gi 74622067712168992699842560 &&
    value == gi 487202471736329918190340109114911684668575495315912449897254854295853231981082219676985696980085542840894604773087946192903901712018369013723101363103870252652627817119127153880757721011050788075618348249907200000 &&
    !(value == 0) && !(denom == 0) && leftNum == (-3 : G)*delta &&
    scale 2 numer.1 == scale denom canonicalTwice.1 &&
    scale 2 numer.2 == scale denom canonicalTwice.2 &&
    det 2 g == -4 &&
    mul canonicalTwice.1 g == mul g original.1 &&
    mul canonicalTwice.2 g == mul g original.2 &&
    mul l g == scale 2 l0 && r == scale 16 (mul g r0) &&
    det 4 (superop (transfer canonicalTwice)) == 256 &&
    sylvester original l0 r0 && sylvester canonicalTwice l r

def collisions : Bool :=
  let c0 := psi cluster [[1,1]] [[1],[0]]
  let c1 := psi cluster [[1,1]] [[0],[1]]
  let g0 := psi ghz [[1,1]] [[1],[1]]
  let g1 := psi ghz [[1,1]] [[1],[-1]]
  let target := build 8 8 fun i j => if i == j && (i == 0 || i == 7) then 1 else 0
  overlap c0 c1 == 0 && overlap c0 c0 == 32 && overlap c1 c1 == 32 &&
    [1,2,3,4].all (fun k => density 0 k (5-k) c0 == density 0 k (5-k) c1) &&
    overlap g0 g1 == 0 && overlap g0 g0 == 2 && overlap g1 g1 == 2 &&
    density 0 3 2 g0 == target && density 0 3 2 g1 == target &&
    density 1 3 1 g0 == target && density 1 3 1 g1 == target

def twoSiteCollision : Bool :=
  let a : Core := ([[⟨-2,-2⟩,-1],[⟨1,1⟩,⟨0,1⟩]], [[0,⟨1,-2⟩],[0,⟨1,-2⟩]])
  let bar := List.map (List.map conj)
  let l : Mat := [[⟨0,1⟩,1]]
  let r : Mat := [[1],[-1]]
  let b := (bar a.1, bar a.2)
  let u := psi a l r
  let v := psi b (bar l) r
  let q := density 0 3 2 u
  let q' := density 0 3 2 v
  det 4 (spanning a) == ⟨-560,1920⟩ && det 4 (spanning b) == ⟨-560,-1920⟩ &&
    det 4 (superop (transfer a)) == 1000 && det 4 (superop (transfer b)) == 1000 &&
    density 0 2 3 u == density 0 2 3 v &&
    atM q 0 1 == ⟨-4000,7000⟩ && atM q' 0 1 == ⟨-4000,-7000⟩ &&
    obsChart q && obsChart q'

def singularChartCollision : Bool :=
  let a : Core := (integerMat [[2,2],[2,4]], integerMat [[4,-1],[4,-2]])
  let u := psi a l0 [[1],[1]]
  let v := psi a l0 [[1],[-1]]
  let q := density 0 3 2 u
  let (_, value, denom, _, numer) := evalChart (firstColumn q)
  det 4 (spanning a) == 20000 && rankFour (superop (transfer a)) == 2 &&
    !(value == 0) && !(denom == 0) && rankFour (superop (transfer numer)) == 2 &&
    q == density 0 3 2 v && decide ((overlap u v).re.natAbs < (overlap u u).re.natAbs)

def expectedAmplitudes : List Int :=
  [4185, 10053, 10009, 24613, 10033, 24061, 24561, 60381, 9729, 23373, 23233, 57133, 23833, 57157, 58329, 143397, 14113, 33901, 33761, 83021, 33721, 80869, 82553, 202949, 34441, 82741, 82249, 202261, 84321, 202221, 206369, 507341]

def expectedPrefix : Mat := integerMat
  [[824556884, 2015861940, 1914438260, 4787585748, 2781179380, 6775555156, 6777411092, 16938542452],
   [2015861940, 4928700692, 4680362196, 11705443892, 6799382612, 16565959604, 16569216884, 41414018004],
   [1914438260, 4680362196, 4444902548, 11115660276, 6457281556, 15731261812, 15735650612, 39327354772],
   [4787585748, 11705443892, 11115660276, 27799906388, 16148242292, 39343413716, 39351182228, 98356442868],
   [2781179380, 6799382612, 6457281556, 16148242292, 9380746132, 22853545204, 22859787444, 57132697364],
   [6775555156, 16565959604, 15731261812, 39343413716, 22853545204, 55680195412, 55691136276, 139197527156],
   [6777411092, 16569216884, 15735650612, 39351182228, 22859787444, 55691136276, 55706665684, 139225009204],
   [16938542452, 41414018004, 39327354772, 98356442868, 57132697364, 139197527156, 139225009204, 347986418324]]

def expectedInterior : Mat := integerMat
  [[1467031604, 3580286068, 3501317780, 8755042516, 3566753108, 8689218452, 8719856820, 21797529844],
   [3580286068, 8738271412, 8544913620, 21368089364, 8704660372, 21207472596, 21280700660, 53200426292],
   [3501317780, 8544913620, 8356493812, 20895300148, 8512555700, 20737937140, 20811169556, 52022618452],
   [8755042516, 21368089364, 20895300148, 52252402292, 21285650164, 51858942772, 52038060372, 130091801492],
   [3566753108, 8704660372, 8512555700, 21285650164, 8673206132, 21129418676, 21203869140, 53004557332],
   [8689218452, 21207472596, 20737937140, 51858942772, 21129418676, 51478362100, 51656002580, 129136800340],
   [8719856820, 21280700660, 20811169556, 52038060372, 21203869140, 51656002580, 51838298420, 129582542196],
   [21797529844, 53200426292, 52022618452, 130091801492, 53004557332, 129136800340, 129582542196, 323948026292]]

def amplitudeChecks : Bool :=
  baseState == expectedAmplitudes.map gi && prefixDensity == expectedPrefix && interior == expectedInterior &&
    firstColumn prefixDensity == ([824556884,2015861940,1914438260,4787585748,
      2781179380,6775555156,6777411092,16938542452] : List Int).map gi

end Cycle23

open Cycle23 in
theorem cycle23_open_mps_quotient_witness_check :
    (24 - (8 + 2 + 1) : Nat) = 13 ∧
    [1,2,3,4].map hermDim = [4,12,28,60] ∧
    (12 : Nat) < 13 ∧ (13 : Nat) ≤ 28 ∧
    rankChecks = true ∧ amplitudeChecks = true ∧ canonicalChecks = true ∧
    collisions = true ∧ twoSiteCollision = true ∧ singularChartCollision = true := by
  decide +kernel

#print axioms cycle23_open_mps_quotient_witness_check
