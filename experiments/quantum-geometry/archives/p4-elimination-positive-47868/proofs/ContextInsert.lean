import ContextAppend
import Batteries.Tactic.OpenPrivate
set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ContextBuild
open D5.S0.Rewriting
open P4Radix.LoadCheck
open IndexedWindow.Bounded (enough big dispatchWide)
open TypedSKCodec (Token Bits putTokens tyTokens encodeResult contextTokens)
open TypedSKValueCodec (bitCode)
open TypedSK (Ty)
open private Scalar Scalar.code Scalar.value arg lit fst snd comp pair sub sub_value dispatch dispatch_value
  from D5.S0.Rewriting.TypedSKRunCode
open private pop typeBits pile from Context
open private stepFast addFast appendFast append_fast_exact catFast cat_fast_exact buildFast from FastContextJoin
open private packets_append from TypeFieldAST
open private frameSize from ContextAppend
open private typePayload from GoalFrameSequenceFast
local notation "budget" => (2^4095 : Nat)

private theorem budgetOK : enough budget := by unfold enough; decide +kernel

private theorem popHit (stk v : Nat) (fit : B 128 stk) (other : B 128 v) :
    Hit budget pop (Nat.pair stk v) := by
  have full := big budgetOK (grow (bound fit other) (by decide))
  apply chain (f full)
  simp only [fst, Nat.unpair_pair]
  exact fastHit le_rfl fit

private theorem popValue (stk v : Nat) : Scalar.value pop (Nat.pair stk v) = stk-1 := by
  simp only [pop, comp, fst, Nat.unpair_pair, P4PairPredecessor.fast_value]

private theorem shortLen {p : Scalar} {x : Nat} (run : Hit budget p x)
    (len : (Scalar.value p x).unpair.1 ≤ 64) (field : Scalar.value p x < budget) :
    Hit budget (sub (comp fst p) (lit 1)) x := by
  have taken := chain run (f field)
  exact subHit budgetOK taken (constHit (limit run) (n:=1) (by decide +kernel))
    (by simp only [comp, fst]; exact len) (by simp only [lit]; decide)

private theorem typeHit (field rest v : Nat) (fit : B 128 (Nat.pair field rest + 1))
    (other : B 128 v) (width : field.unpair.1 ≤ 64) (small : field.unpair.2 < 2^20) :
    Hit budget typeBits (Nat.pair (Nat.pair field rest + 1) v) := by
  let x := Nat.pair (Nat.pair field rest + 1) v
  let raw := comp fst pop
  have popped := popHit _ _ fit other
  have popEq : Scalar.value pop x = Nat.pair field rest := by
    simp only [x, popValue, Nat.add_sub_cancel]
  have fieldFit : field < budget :=
    (Nat.left_le_pair _ _).trans_lt ((Nat.le_succ _).trans_lt (grow fit (by decide : 128 ≤ 4095)))
  have hasRaw : Hit budget raw x := chain popped (f (by
    rw [popEq]
    exact (Nat.le_succ _).trans_lt (grow fit (by decide : 128 ≤ 4095))))
  have value : Scalar.value raw x = field := by
    simp only [raw, comp, popEq, fst, Nat.unpair_pair]
  have lengthHit := shortLen hasRaw (by rw [value]; exact width) (by rw [value]; exact fieldFit)
  have payload : Hit budget (comp snd raw) x := chain hasRaw (s (by rw [value]; exact fieldFit))
  have divHit : Hit budget (comp P4PairHalf.halve (comp snd raw)) x := by
    apply chain payload
    simp only [comp, value, snd]
    exact halfHit le_rfl small
  unfold typeBits
  apply both
  · exact lengthHit
  · apply chain divHit
    simp only [comp, value, snd, P4PairHalf.halve_value]
    exact f (big budgetOK (bound (p:=512) (by unfold B; omega) (by unfold B; omega)))

private theorem typeValue (t : Ty) (rest v : Nat) :
    Scalar.value typeBits (Nat.pair (Nat.pair (bitCode (typePayload t)) rest + 1) v) =
      bitCode (putTokens (tyTokens t)) := by
  simp only [typeBits, pop, comp, pair, fst, snd, sub_value, lit, Nat.unpair_pair,
    P4PairPredecessor.fast_value, P4PairHalf.halve_value, Nat.add_sub_cancel, typePayload,
    encodeResult, bitCode, List.length_cons, Lax51Proofs.RamToTM.bitsValue, Nat.bit_val, Bool.toNat_true]
  congr 1
  omega

private theorem assumptionHit (ts : List Token) (h : (putTokens (ts ++ [.addAssumption])).length ≤ 64) :
    Hit budget (appendFast .addAssumption) (bitCode (putTokens ts)) := by
  rw [packets_append] at h
  have size := frameSize (putTokens ts) (by simp only [List.length_append] at h; omega)
  have fit := big budgetOK (grow size (by decide))
  apply chain (both (idHit fit) (constHit fit (n:=bitCode (putTokens [.addAssumption])) (by decide +kernel)))
  simp only [pair, lit, arg, id_eq]
  exact appendHit _ _ h

private theorem pushTerms (x : Nat) (ts us : List Token)
    (input : Hit budget (pair snd typeBits) x)
    (same : Scalar.value (pair snd typeBits) x = Nat.pair (bitCode (putTokens ts)) (bitCode (putTokens us)))
    (joined : (putTokens ts ++ putTokens us).length ≤ 64)
    (h : (putTokens (ts ++ us ++ [.addAssumption])).length ≤ 64) :
    Hit budget addFast x := by
  have encoded : Hit budget (comp catFast (pair snd typeBits)) x :=
    chain input (by rw [same]; exact appendHit _ _ joined)
  have followed : Scalar.value (comp catFast (pair snd typeBits)) x =
      bitCode (putTokens (ts ++ us)) := by
    simp only [comp, same, cat_fast_exact, packets_append]
  rw [addFast]
  refine chain encoded ?_
  rw [followed]
  exact assumptionHit _ h

private theorem insertHit (t : Ty) (tail : Nat) (ts : List Token)
    (fit : B 128 (Nat.pair (bitCode (typePayload t)) tail + 1))
    (width : (bitCode (typePayload t)).unpair.1 ≤ 64)
    (small : (bitCode (typePayload t)).unpair.2 < 2^20)
    (h : (putTokens (ts ++ tyTokens t ++ [.addAssumption])).length ≤ 64) :
    Hit budget addFast (Nat.pair (Nat.pair (bitCode (typePayload t)) tail + 1)
      (bitCode (putTokens ts))) := by
  have joined : (putTokens ts ++ putTokens (tyTokens t)).length ≤ 64 := by
    rw [packets_append, packets_append] at h
    simp only [List.length_append] at h ⊢
    omega
  have other := frameSize (putTokens ts) (by simp only [List.length_append] at joined; omega)
  have full := big budgetOK (grow (bound fit other) (by decide))
  have ty := typeHit (bitCode (typePayload t)) tail (bitCode (putTokens ts)) fit other width small
  let x := Nat.pair (Nat.pair (bitCode (typePayload t)) tail + 1) (bitCode (putTokens ts))
  have input : Hit budget (pair snd typeBits) x := both (s full) ty
  have same : Scalar.value (pair snd typeBits) x =
      Nat.pair (bitCode (putTokens ts)) (bitCode (putTokens (tyTokens t))) := by
    simp only [pair, snd, x, Nat.unpair_pair, typeValue]
  exact pushTerms x ts (tyTokens t) input same joined h

#print axioms insertHit
end Roadmap45.ContextBuild
