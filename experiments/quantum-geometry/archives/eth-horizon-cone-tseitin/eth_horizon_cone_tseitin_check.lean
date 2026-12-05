/- The crossover certificates are integer inequalities. Monotonicity and the
   interpretation in terms of logarithms are established separately. -/
set_option maxRecDepth 100000
set_option maxHeartbeats 0
set_option exponentiation.threshold 60000

private abbrev crossoverBrackets : Prop :=
  (4 : Nat)^2 = 2^4 ∧ (16 : Nat)^4 = 2^16 ∧
  (23 : Nat)^1000 > 2^4439 ∧ (24 : Nat)^1000 < 2^4632 ∧
  (559 : Nat) * 59^2 < 1395^2 ∧ (559 : Nat)^5900 > 2^53847 ∧
  (544 : Nat)^2 < 560 * 23^2 ∧ (560 : Nat)^2875 < 2^26248 ∧
  (57 : Nat) * 9^2 < 68^2 ∧ (57 : Nat)^1125 > 2^6562 ∧
  (38 : Nat)^2 < 58 * 5^2 ∧ (58 : Nat)^625 < 2^3667

private def pairAt (k : Nat) : Nat × Nat :=
  Nat.rec (0, 1) (fun _ (a, b) => (b, a + b)) k

private def fibonacciCheck (k : Nat) : Bool :=
  let (a, next) := pairAt k
  let b := a + next
  let signedDefect : Int := (a : Int)^2 + (b : Int)^2 - 3 * a * b
  decide (signedDefect = (-1 : Int)^k)

private structure Cuts where
  a : Nat
  b : Nat
  c : Nat
  d : Nat

private def Cuts.bridge (q : Cuts) : Nat := 3 * q.a * q.c
private def Cuts.outer (q : Cuts) : Nat := min (q.a * q.d) (q.b * q.c)
private def Cuts.fourth (q : Cuts) : Nat := 3 * q.b * q.d

private def Cuts.inCone (q : Cuts) : Bool :=
  decide (q.a^2 + q.b^2 ≤ 3*q.a*q.b ∧ q.c^2 + q.d^2 ≤ 3*q.c*q.d)

private def Cuts.outsideOuter (q : Cuts) : Bool :=
  !q.inCone && q.outer < q.bridge

private def Cuts.tied (q : Cuts) : Bool := q.bridge == q.outer
private def Cuts.bridgeWins (q : Cuts) : Bool := q.bridge < q.outer

private def Cuts.valid (q : Cuts) : Bool := decide (
  q.fourth ≥ 3 * max (q.a * q.d) (q.b * q.c) ∧
  3 * max (q.a * q.d) (q.b * q.c) > q.outer ∧
  min (min q.bridge q.outer) q.fourth = min q.bridge q.outer ∧
  (q.inCone = true → q.bridge > max (q.a * q.d) (q.b * q.c)) ∧
  (q.bridge < q.outer ↔ q.b > 3*q.a ∧ q.d > 3*q.c) ∧
  (q.bridge = q.outer ↔ (q.b = 3*q.a ∧ q.d ≥ 3*q.c) ∨
                        (q.d = 3*q.c ∧ q.b ≥ 3*q.a)))

private def grid : List Cuts :=
  (List.range' 1 12).flatMap fun a =>
    (List.range' a (13 - a)).flatMap fun b =>
      (List.range' 1 12).flatMap fun c =>
        (List.range' c (13 - c)).map fun d => ⟨a, b, c, d⟩

private abbrev Literal := Nat × Bool
private abbrev Clause := List Literal

private def xorClauses (x y z : Nat) : List Clause :=
  [[(x, true), (y, true), (z, false)],
   [(x, true), (y, false), (z, true)],
   [(x, false), (y, true), (z, true)],
   [(x, false), (y, false), (z, false)]]

private def andClauses (x y z : Nat) : List Clause :=
  [[(x, false), (y, false), (z, true)],
   [(x, true), (z, false)],
   [(y, true), (z, false)]]

private def fullAdderFragment : List Clause :=
  xorClauses 0 1 3 ++ xorClauses 3 2 4 ++ andClauses 0 1 5 ++ andClauses 3 2 6

private def bit (value index : Nat) : Bool := (value / 2^index) % 2 == 1

private def satisfies (assignment : Nat) : Bool :=
  fullAdderFragment.all fun clause =>
    clause.any fun (index, sign) => bit assignment index == sign

private def liftInput (input : Nat) : Nat :=
  let x1 := bit input 0
  let x2 := bit input 1
  let x3 := bit input 2
  let s1 := x1 != x2
  let sum := s1 != x3
  let c1 := x1 && x2
  let c2 := s1 && x3
  input + (if s1 then 8 else 0) + (if sum then 16 else 0) +
    (if c1 then 32 else 0) + (if c2 then 64 else 0)

private def satisfyingAssignments : List Nat := (List.range 128).filter satisfies

private def getOr (fallback : α) : List α → Nat → α
  | [], _ => fallback
  | x :: _, 0 => x
  | _ :: rest, n + 1 => getOr fallback rest n

private def f0 : Fin 4 := ⟨0, by decide⟩
private def f1 : Fin 4 := ⟨1, by decide⟩
private def f2 : Fin 4 := ⟨2, by decide⟩
private def f3 : Fin 4 := ⟨3, by decide⟩

private def catalog (address coordinate : Fin 4) : Fin 4 :=
  let rows := [[f0, f1, f2, f3], [f1, f2, f3, f0],
               [f2, f3, f0, f1], [f3, f0, f1, f2]]
  getOr f0 (getOr [] rows address.val) coordinate.val

private def twist (value : Fin 4) : Fin 4 :=
  ⟨(value.val + 1) % 4, Nat.mod_lt _ (by decide)⟩

private def latent (address : Fin 4) : Fin 4 := address
private def diagonal (address : Fin 4) : Fin 4 := twist (catalog address (latent address))
private def addresses : List (Fin 4) := [f0, f1, f2, f3]

theorem cycle21_eth_horizon_cone_tseitin_check :
    crossoverBrackets ∧
    (List.range' 1 20).all fibonacciCheck = true ∧
    grid.length = 6084 ∧ grid.all Cuts.valid = true ∧
    (grid.filter Cuts.inCone).length = 2916 ∧
    (grid.filter Cuts.outsideOuter).length = 2684 ∧
    (grid.filter Cuts.tied).length = 160 ∧
    (grid.filter Cuts.bridgeWins).length = 324 ∧
    (Cuts.mk 2 3 2 3).inCone = true ∧
    (Cuts.mk 3 8 3 8).outsideOuter = true ∧
    (Cuts.mk 1 3 1 4).tied = true ∧
    (Cuts.mk 1 4 1 4).bridgeWins = true ∧
    fullAdderFragment.length = 14 ∧
    fullAdderFragment.all (fun clause => clause.length ≤ 3) = true ∧
    satisfyingAssignments.length = 8 ∧
    (List.range 8).all (fun input =>
      (satisfyingAssignments.filter (fun assignment => assignment % 8 == input)) ==
        [liftInput input]) = true ∧
    (addresses.map diagonal).map Fin.val = [1, 3, 1, 3] ∧
    addresses.all (fun value => (twist value).val != value.val) = true ∧
    addresses.all (fun i => (diagonal i).val != (catalog i (latent i)).val) = true := by
  decide +kernel

#print axioms cycle21_eth_horizon_cone_tseitin_check
