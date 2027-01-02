import SlotJobV5

set_option autoImplicit false
namespace Roadmap45.Discovery
open D5.S0.Rewriting
open TypedSK (Ty)
open TypedSKProofSearch (Entry State Rule)
open P4WorldIndices (world numberedRule markedStates)
open Roadmap45.TermTable (job queue)
open Nat.Partrec (Code)
open TypeFieldSequence (pack)
open private getBit bit_value powerOfTwo power_value slot_state multiply from BitmapRoundCode
open private build joined applied from SlotJobV5
open private states state_count marked rule? sift from D5.S0.Rewriting.TypedSKProofSearch
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit fst snd comp pair inc
  dispatch dispatch_value repeatStep sub sub_value from D5.S0.Rewriting.TypedSKRunCode

private def f (x : Scalar) := comp fst x
private def s (x : Scalar) := comp snd x
private def setup := fst
private def dims := f setup
private def width := s dims
private def marks := s setup
private def index := f snd
private def entries := s snd
private def divisorStep : Scalar :=
  let d := fst
  let q := f snd
  let r := s snd
  let nextR := comp inc r
  let enough := sub d nextR
  pair d (dispatch enough (pair (comp inc q) (lit 0)) (pair q nextR))

private def divideByWidth : Scalar :=
  comp snd (comp (repeatStep divisorStep) (pair (pair snd (lit 0)) fst))

private theorem divideByWidth_value (pos d : Nat) (positive : 0 < d) :
    Scalar.value divideByWidth (Nat.pair pos d) = Nat.pair (pos/d) (pos%d) := by
  have iter (k : Nat) : ((Scalar.value divisorStep)^[k]) (Nat.pair d 0) =
      Nat.pair d (Nat.pair (k/d) (k%d)) := by
    induction k with
    | zero => simp; rfl
    | succ k ih =>
      rw [Function.iterate_succ_apply', ih]
      have lo := Nat.mod_lt k positive
      have div := Nat.mod_add_div k d
      simp only [divisorStep, pair, fst, snd, comp, f, s, inc, dispatch_value, sub_value,
        Nat.unpair_pair, lit]
      by_cases h : k%d+1 < d
      · have ne : d - (k%d+1) ≠ 0 := by omega
        have le : (k+1)%d = k%d+1 := by
          rw [show k+1 = k%d+1 + d*(k/d) by omega, Nat.add_mul_mod_self_left,
            Nat.mod_eq_of_lt h]
        have divEq : (k+1)/d = k/d := by
          rw [show k+1 = k%d+1 + d*(k/d) by omega, Nat.add_mul_div_left _ _ positive,
            Nat.div_eq_of_lt h, Nat.zero_add]
        rw [ite_eq_right ne, le, divEq]
      · have ne : d - (k%d+1) = 0 := by omega
        have exact : k+1 = d*(k/d+1) := by rw [Nat.mul_add, Nat.mul_one]; omega
        rw [ite_eq_left ne, exact]
        simp [positive]
  simp only [divideByWidth, comp, snd, fst, pair, lit, repeatStep, Nat.unpair_pair, iter]

private def coordinates := comp (divideByWidth) (pair index width)
private def current := comp build (pair dims (pair marks coordinates))
private def wasMarked := comp getBit (pair marks index)
private def push := pair (pair (lit 1) current) entries
private def step := pair setup (pair (comp inc index)
  (dispatch wasMarked (dispatch current entries push) entries))

private def state (u : List Ty) (old pos jobs : Nat) :=
  Nat.pair (Nat.pair (Nat.pair (pack u) u.length) old) (Nat.pair pos jobs)

private theorem at_position (u : List Ty) (old pos jobs : Nat) (positive : 0 < u.length) :
    Scalar.value current (state u old pos jobs) =
      Scalar.value build (slot u old (pos/u.length) (pos%u.length)) := by
  have col : Scalar.value coordinates (state u old pos jobs) =
      Nat.pair (pos/u.length) (pos%u.length) := by
    rw [coordinates, applied, joined]
    have ip : Scalar.value index (state u old pos jobs) = pos := by
      simp [index, f, comp, fst, snd, state]
    have wd : Scalar.value width (state u old pos jobs) = u.length := by
      simp [width, dims, setup, f, s, comp, fst, snd, state]
    rw [ip, wd, divideByWidth_value _ _ positive]
  rw [current, applied, joined, joined, col]
  simp only [dims, setup, marks, f, s, comp, fst, snd, state, Nat.unpair_pair, slot]

private theorem step_exact (u : List Ty) (old pos jobs : Nat)
    (positive : 0 < u.length) :
    let code := Scalar.value build (slot u old (pos/u.length) (pos%u.length))
    Scalar.value step (state u old pos jobs) =
      state u old (pos+1) (if old.testBit pos || code == 0 then jobs
        else Nat.pair (Nat.pair 1 code) jobs) := by
  intro code
  have prior : Scalar.value wasMarked (state u old pos jobs) =
      if old.testBit pos then 1 else 0 := by
    simp only [wasMarked, comp, pair, marks, index, setup, f, s, fst, snd, state,
      Nat.unpair_pair, bit_value]
  have key : Scalar.value current (state u old pos jobs) = code :=
    at_position u old pos jobs positive
  rw [step, joined, joined, dispatch_value, prior, dispatch_value, key, push, joined, joined, key]
  simp only [lit, setup, index, entries,
    f, s, comp, fst, snd, inc, state, Nat.unpair_pair]
  cases old.testBit pos <;> by_cases zero : code = 0 <;> simp [zero]

private def discovered (u : List Ty) (old : List Entry) (s : State) : Option Entry :=
  if marked old s then none else (rule? u old s).map (fun r => (s,r))

private def stateJobs (u : List Ty) (old : List Entry) (pos : Nat) : Option Entry :=
  (states u)[pos]?.bind (discovered u old)

private def store (u : List Ty) (jobs : Nat) : Option Entry → Nat
  | none => jobs
  | some e => Nat.pair (Nat.pair 1 (job u e)) jobs


#print axioms step_exact
end Roadmap45.Discovery
