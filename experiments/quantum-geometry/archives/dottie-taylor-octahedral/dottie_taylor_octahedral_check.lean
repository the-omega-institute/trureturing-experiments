/- Cycle 20 finite certificates, Lean v4.35.0. This file uses implicit Init. -/

set_option maxRecDepth 8192
set_option maxHeartbeats 3000000

-- Integer coefficients in descending order. The returned value is d^degree f(a/d).
private def evalScaled (coefficients : List Int) (a d : Int) : Int :=
  match coefficients with
  | [] => 0
  | first :: rest =>
    (rest.foldl (fun (value, scale) c => (a * value + c * scale, d * scale))
      (first, d)).1

private def cosine4 : List Int := [1, 0, -12, 0, 24]
private def cosine6 : List Int := [-1, 0, 30, 0, -360, 0, 720]
private def sine5 : List Int := [1, 0, -20, 0, 120, 0]

private def intervalCheck (a b c d k l : Int) : Bool :=
  decide (a * 720 * d^6 < b * evalScaled cosine6 c d) &&
  decide (d * evalScaled cosine4 a b < c * 24 * b^4) &&
  decide (l * evalScaled sine5 c d < k * 120 * d^5)

private structure RootCase where
  coefficients : List Int
  lower : Int
  upper : Int
  denominator : Int
  prime : Nat

private def cases : List RootCase := [
  ⟨[-1, -2, 2], 73205, 73206, 10^5, 5⟩,
  ⟨[1, 0, -12, -24, 24], 739219, 739220, 10^6, 13⟩,
  ⟨[-1, 0, 30, 0, -360, -720, 720], 7390838, 7390839, 10^7, 7⟩,
  ⟨[1, 0, -56, 0, 1680, 0, -20160, -40320, 40320], 739085141, 739085142, 10^9, 13⟩,
  ⟨[-1, 0, 90, 0, -5040, 0, 151200, 0, -1814400, -3628800, 3628800],
      73908513318, 73908513319, 10^11, 17⟩,
  ⟨[1, 5, 12, -12], 7388959, 7388960, 10^7, 7⟩,
  ⟨[13, -313, 660, 6900, 15120, -15120], 73908514, 73908515, 10^8, 29⟩,
  ⟨[2, 1, 2, -1], 3760858, 3760859, 10^7, 3⟩,
  ⟨[1, 1, 1, -1], 5436890, 5436891, 10^7, 3⟩
]

private def hasSignChange (c : RootCase) : Bool :=
  decide (0 < c.lower ∧ c.lower < c.upper ∧ c.upper < c.denominator) &&
  decide (evalScaled c.coefficients c.lower c.denominator *
    evalScaled c.coefficients c.upper c.denominator < 0)

-- Finite-field polynomials use ascending coefficients and [] for zero.
private def prime (n : Nat) : Bool :=
  decide (2 ≤ n) && (List.range n).all (fun i => i < 2 || n % i != 0)

private def trim (p : Int) (f : List Int) : List Int :=
  (((f.map (· % p)).reverse.dropWhile (fun c => decide (c = 0))).reverse)

private def add (f g : List Int) : List Int :=
  match f, g with
  | [], g => g
  | f, [] => f
  | a :: f, b :: g => (a + b) :: add f g

private def mul (f g : List Int) : List Int :=
  match f with
  | [] => []
  | a :: rest => add (g.map (a * ·)) (0 :: mul rest g)

private def subtract (f g : List Int) : List Int :=
  add f (g.map (- ·))

private def divideSteps (p : Int) (g : List Int) (inverseLead : Int) :
    Nat → List Int → List Int
  | 0, f => f
  | fuel + 1, f =>
    if f.isEmpty || f.length < g.length then f
    else
      let shift := f.length - g.length
      let scale := (f.getLastD 0 * inverseLead) % p
      let next := subtract f (List.replicate shift 0 ++ g.map (scale * ·))
      divideSteps p g inverseLead fuel (trim p next)

private def rem (p : Nat) (f g : List Int) : List Int :=
  let modulus : Int := p
  let reduced := trim modulus f
  let inverseLead := (g.getLastD 0 ^ (p-2)) % modulus
  divideSteps modulus g inverseLead reduced.length reduced

private def gcd (p : Nat) : Nat → List Int → List Int → List Int
  | 0, _, _ => []
  | fuel + 1, f, g => if g.isEmpty then f else gcd p fuel g (rem p f g)

private def powModLoop (p : Nat) (modulus : List Int) :
    Nat → Nat → List Int → List Int → List Int
  | 0, _, _, result => result
  | fuel+1, exponent, base, result =>
    if exponent = 0 then result
    else
      let result := if exponent % 2 = 1 then rem p (mul result base) modulus else result
      let squared := rem p (mul base base) modulus
      powModLoop p modulus fuel (exponent / 2) squared result

private def powMod (p : Nat) (modulus base : List Int) (exponent : Nat) : List Int :=
  powModLoop p modulus exponent exponent base [1]

private def indeterminate : List Int := [0, 1]

-- Rabin's criterion: X^(p^n) = X modulo f, and gcd(f, X^(p^(n/r))-X)
-- is constant for every prime r dividing n. Each Frobenius step is computed.
private def frobenius (p n : Nat) (f : List Int) : Nat → List Int → Bool
  | 0, residue => decide (residue = indeterminate)
  | remaining + 1, residue =>
    let step := n - remaining
    let next := powMod p f residue p
    let needsGcd := step != 0 && n % step == 0 && prime (n / step)
    let gcdOk := !needsGcd || (gcd p (n+2) f (trim p (subtract next indeterminate))).length == 1
    gcdOk && frobenius p n f remaining next

private def rabin (c : RootCase) : Bool :=
  let f := trim c.prime c.coefficients.reverse
  let n := c.coefficients.length - 1
  prime c.prime && f.length == c.coefficients.length &&
    n ≥ 2 && frobenius c.prime n f n indeterminate

private def insertEverywhere (x : Nat) : List Nat → List (List Nat)
  | [] => [[x]]
  | y :: ys => (x :: y :: ys) :: (insertEverywhere x ys).map (y :: ·)

private def permutations : List Nat → List (List Nat)
  | [] => [[]]
  | x :: xs => (permutations xs).flatMap (insertEverywhere x)

private def signChoices : Nat → List (List Int)
  | 0 => [[]]
  | n + 1 => (signChoices n).flatMap (fun xs => [1 :: xs, -1 :: xs])

private def inversions : List Nat → Nat
  | [] => 0
  | x :: xs => (xs.countP (· < x)) + inversions xs

private def permutationSign (p : List Nat) : Int :=
  if inversions p % 2 == 0 then 1 else -1

-- A column stores its index, the row of its unique nonzero entry, and that entry.
private def matrixColumns (p : List Nat) (s : List Int) : List (Nat × Nat × Int) :=
  (p.zip s).zipIdx.map (fun ((row, sign), column) => (column, row, sign))

-- A Leibniz term for det(Q - lambda I), where rows lists one row per column.
private def determinantTerm (lambda : Int) (columns : List (Nat × Nat × Int))
    (rows : List Nat) : Int :=
  (columns.zip rows).foldl (fun term ((column, nonzeroRow, sign), row) =>
    let entry := (if row = nonzeroRow then sign else 0) - (if row = column then lambda else 0)
    term * entry) 1

private def determinant (terms : List (List Nat × Int))
    (columns : List (Nat × Nat × Int)) (lambda : Int) : Int :=
  terms.foldl (fun total (rows, sign) => total + sign * determinantTerm lambda columns rows) 0

-- Census order is (both, only +1, only -1, neither), each with det +1 then -1.
private def classIndex (plus minus : Bool) : Nat :=
  if plus then (if minus then 0 else 2) else (if minus then 4 else 6)

private def tally (terms : List (List Nat × Int)) (odd : Bool)
    (counts : List Nat × Bool) (p : List Nat) (s : List Int) : List Nat × Bool :=
  let columns := matrixColumns p s
  let det := permutationSign p * s.foldl (· * ·) 1
  let plus := decide (determinant terms columns 1 = 0)
  let minus := decide (determinant terms columns (-1) = 0)
  let obeysDichotomy := if odd then (if det = 1 then plus else minus)
    else (decide (det ≠ -1) || (plus && minus))
  let obeysFreeCase := plus || minus || decide (det = 1)
  let index := classIndex plus minus + (if det = 1 then 0 else 1)
  (counts.1.modify index (· + 1), counts.2 && decide (determinant terms columns 0 = det) && obeysDichotomy && obeysFreeCase)

-- Terms outside this support have a zero matrix entry for all signs and lambda.
private def supportedTerm (nonzeroRows candidate : List Nat) : Bool :=
  (nonzeroRows.zip candidate).zipIdx.all
    (fun ((nonzeroRow, candidateRow), column) => candidateRow == nonzeroRow || candidateRow == column)

private def census (m : Nat) : List Nat × Bool :=
  let ps := permutations (List.range m)
  let signs := signChoices m
  let determinantTerms := ps.map (fun p => (p, permutationSign p))
  ps.foldl (fun counts p =>
    let supported := determinantTerms.filter (fun (rows, _) => supportedTerm p rows)
    signs.foldl (fun counts s => tally supported (m % 2 == 1) counts p s) counts)
    (List.replicate 8 0, true)

theorem _root_.cycle20_dottie_taylor_octahedral_check :
    intervalCheck 2 3 4 5 18 25 = true ∧
    intervalCheck 8 11 3 4 7 10 = true ∧
    evalScaled sine5 4 5 * 46875 = 33628 * 120 * 5^5 ∧
    evalScaled sine5 3 4 * 40960 = 27921 * 120 * 4^5 ∧
    33628 < 33632 ∧
    33632 * 25 < 18 * 46875 ∧
    27921 * 25600 < 17451 * 40960 ∧
    17451 * 10 < 7 * 25600 ∧
    cases.all hasSignChange = true ∧
    cases.all rabin = true ∧
    census 1 = ([0, 0, 1, 0, 0, 1, 0, 0], true) ∧
    census 2 = ([0, 4, 1, 0, 1, 0, 2, 0], true) ∧
    census 3 = ([9, 9, 15, 0, 0, 15, 0, 0], true) ∧
    census 4 = ([42, 192, 45, 0, 45, 0, 60, 0], true) := by
  decide +kernel

#print axioms cycle20_dottie_taylor_octahedral_check
