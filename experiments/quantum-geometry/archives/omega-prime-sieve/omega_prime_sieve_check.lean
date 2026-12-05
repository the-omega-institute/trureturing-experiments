set_option exponentiation.threshold 1100
set_option maxRecDepth 4096
set_option maxHeartbeats 4000000

structure QRat where
  num : Nat
  den : Nat
deriving DecidableEq

def QRat.mul (a b : QRat) : QRat :=
  let num := a.num * b.num
  let den := a.den * b.den
  let g := Nat.gcd num den
  ⟨num / g, den / g⟩

def isPrime (n : Nat) : Bool :=
  n >= 2 && (List.range (n - 2)).all (fun k => n % (k + 2) != 0)

def primeSieveProduct (x : Nat) : QRat :=
  (List.range (x + 1)).foldl
    (fun value p => if isPrime p then value.mul ⟨p^2, p^2 - 1⟩ else value)
    ⟨1, 1⟩

def moebius (n : Nat) : Int :=
  if n == 0 then 0 else
    ((List.range (n - 1)).foldl
      (fun (remaining, sign) k =>
        let d := k + 2
        if remaining % d != 0 then (remaining, sign)
        else
          let quotient := remaining / d
          if quotient % d == 0 then (1, 0)
          else (quotient, -sign))
      (n, (1 : Int))).2

def mertens (n : Nat) : Int :=
  (List.range n).foldl (fun sum k => sum + moebius (k + 1)) 0

-- The pair accumulates M(k) and the conjunction of all inequalities through k.
def mertensBoundsThrough (n : Nat) : Bool :=
  ((List.range n).foldl
    (fun (sum, valid) k =>
      let next := sum + moebius (k + 1)
      (next, valid && decide (next^2 ≤ (Int.ofNat (k + 1)))))
    ((0 : Int), true)).2

theorem cycle15_omega_prime_sieve_check :
    primeSieveProduct 5 = ⟨25, 16⟩ ∧
    primeSieveProduct 31 = ⟨82920037520482019, 50722704772300800⟩ ∧
    (3 : Nat)^12 = 2^19 + 7153 ∧
    (3 : Nat)^4 = 2^4 * 5 + 1 ∧
    (3 : Nat)^8 * 5 = 2^15 + 37 ∧
    (2 : Nat)^7 = 5^3 + 3 ∧
    (3 : Nat)^53 > 2^84 ∧
    (3 : Nat)^665 > 2^1054 ∧
    mertens 100 = 1 ∧
    mertens 200 = -8 ∧
    mertensBoundsThrough 200 = true := by decide

#print axioms cycle15_omega_prime_sieve_check
