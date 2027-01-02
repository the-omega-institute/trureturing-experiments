import ASTStackCapacity
import ScanRestPath

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.ASTTableCapacity

open Nat.Partrec (Code)
open D5.S0.Rewriting D5.S0.Rewriting.P4Radix P4Radix.LoadCheck
open Roadmap45.IndexedWindow.Bounded (enough big dispatchWide)
open P4Radix.Checker.Wide (evaln_comp_frame)
open TypedSKCodec (Bits encodeResult)
open TypedSKValueCodec (bitCode)
open TypeFieldAST (success)
open TypedSK (Ty)
open P4PreparedEliminationRoot (A C)
local notation "rootB" => P4PreparedEliminationRoot.B
local notation "ceiling" => GuardBounds.cap
open private Scalar Scalar.code Scalar.correct Scalar.value fst snd lit inc comp pair arg pred dispatch
  dispatch_value choose repeatStep from D5.S0.Rewriting.TypedSKRunCode
open private Control Mode nextBit tagged controlNum modeNum stackNum accepted typeResult
  bitStep bitStep_value finish active wire finish_live from TypeFieldAST
open private bitStep applyArrow mkState flag mode phase count headCode tailCode wrap
  from TypeFieldAST
open private D5.S0.Rewriting.TypeFieldAST.stack D5.S0.Rewriting.TypeFieldAST.push
  from TypeFieldAST
open private D5.S0.Rewriting.P4OrderedASTTable.env D5.S0.Rewriting.P4OrderedASTTable.state
  D5.S0.Rewriting.P4OrderedASTTable.scan D5.S0.Rewriting.P4OrderedASTTable.start
  D5.S0.Rewriting.P4OrderedASTTable.tick from OrderedASTTable
open private finishDigit widthGuard valueGuard fieldCode oneBit noBit finish_digit bitsOf
  from OrderedASTTable
open private enterBranch fitsWidthHit compareAdmissible powerHit from PositiveFrontCapacity
open private flagGate projectionHit from ScanIngressCapacity
open private powerAt power_at from GoalFieldGuarded
open private lessFlag lessFlag_value from PairBoundaryCode
open private branch from AtomSingleTest
open private evaln_pair_at evaln_comp_at from GuardBounds
open private id_at from LoadedCap

private theorem pickDispatch {x : Nat} {p u v : Scalar} (domain : B 1024 x)
    (test : Hit ceiling p x) (flag : B 512 (Scalar.value p x))
    (body : Hit ceiling (if Scalar.value p x = 0 then u else v) x)
    (out : B 512 (Scalar.value (if Scalar.value p x = 0 then u else v) x)) :
    Hit ceiling (dispatch p u v) x := by
  apply dispatchWide enoughCap domain test flag
  · intro h
    simpa only [ite_eq_left h] using And.intro body out
  · intro h
    simpa only [ite_eq_right h] using And.intro body out

private theorem validateWidth {x : Nat} (size : B 256 x) (w : x.unpair.1 ≤ 20) :
    Hit ceiling widthGuard x := by
  have fit := big enoughCap (grow size (by decide))
  apply chain (both (f fit) (constHit fit (n:=21) (by decide +kernel)))
  simp only [pair, fst, lit]
  exact compareAdmissible enoughCap (w.trans_lt (by decide)) (by unfold B; decide)

private theorem validateValue {x : Nat} (size : B 256 x) (w : x.unpair.1 ≤ 20)
    (data : B 128 x.unpair.2) : Hit ceiling valueGuard x := by
  have fit := big enoughCap (grow size (by decide))
  have stop : x.unpair.1 < 0+2^5 := w.trans_lt (by decide)
  have power := powerHit enoughCap 5 0 x.unpair.1 (by decide)
    (w.trans_lt (by decide)) (Nat.zero_le _) stop
  have run := chain (f fit) power
  have toPair : Scalar.value (pair snd (comp (powerAt 5 0) fst)) x =
      Nat.pair x.unpair.2 (2^x.unpair.1) := by
    simp only [pair, comp, fst, snd, power_at 5 0 _ (Nat.zero_le _) stop]
  have second : B 128 (2^x.unpair.1) := Nat.pow_lt_pow_right (by decide) (by omega)
  have child : Hit ceiling lessFlag (Scalar.value (pair snd (comp (powerAt 5 0) fst)) x) :=
    toPair.symm ▸ compareAdmissible enoughCap data second
  exact chain (both (s fit) run) child

open Lax51Proofs.RamToTM (bitsValue)
open P4Radix.ImportWord (word convert convert_value)
open private convertWide from PositiveFrontCapacity
open private bitsValue_bound from D5.S0.Rewriting.TypedSKValueCodec

private def fieldStart (bytes : Bits) : Nat :=
  Nat.pair (Nat.pair bytes.length (word 5 (bitsValue bytes))) 2

private theorem fieldStartHit (bytes : Bits) (w : bytes.length ≤ 20) :
    (Scalar.code D5.S0.Rewriting.P4OrderedASTTable.start).evaln ceiling (bitCode bytes) =
      some (fieldStart bytes) := by
  have data := (bitsValue_bound bytes).trans_le (Nat.pow_le_pow_right (by decide : 0 < 2)
    (show bytes.length ≤ 2^5 by omega))
  have small : B 64 (bitCode bytes) := bound (p:=32) (w.trans_lt (by decide)) data
  have fit := small.trans_le (by decide +kernel : 2^64 ≤ ceiling)
  have converted := chain (s fit) (show Hit ceiling (convert 5) (Scalar.value snd (bitCode bytes)) from by
    simp only [snd, bitCode, Nat.unpair_pair]
    exact convertWide 5 _ (by decide) data)
  have boot := both (both (f fit) converted) (constHit fit (n:=2) (by decide +kernel))
  simp only [Hit, pair, lit, fst, snd, comp, bitCode, Nat.unpair_pair,
    convert_value _ _ data, fieldStart,

    ] at boot ⊢
  exact boot

private theorem fieldIngress (bytes : Bits) (w : bytes.length ≤ 20) :
    (Scalar.code fieldCode).evaln ceiling (bitCode bytes) =
      (((Scalar.code (D5.S0.Rewriting.P4OrderedASTTable.scan 0 20)).evaln ceiling (fieldStart bytes)).bind
        ((Scalar.code finishDigit).evaln ceiling)) := by
  let x := bitCode bytes
  have value := bitsValue_bound bytes
  have W : x.unpair.1 ≤ 20 := by simpa only [x, bitCode, Nat.unpair_pair] using w
  have D : B 128 x.unpair.2 := by
    simp only [x, bitCode, Nat.unpair_pair]
    exact value.trans_le (Nat.pow_le_pow_right (by decide) (by omega))
  have size : B 256 x := by
    apply bound (p:=128) (w.trans_lt (by decide))
    simpa only [x, bitCode, Nat.unpair_pair] using D
  have inside : Scalar.value widthGuard x = 1 := by
    simp only [widthGuard, comp, pair, fst, lit, lessFlag_value, show x.unpair.1 < 21 by omega, ite_true]
  have valid : Scalar.value valueGuard x = 1 := by
    have Width : bytes.length < 0+2^5 := w.trans_lt (by decide)
    simp only [valueGuard, comp, pair, snd, fst, power_at 5 0 _ (Nat.zero_le _) Width, lessFlag_value,
      x, bitCode, Nat.unpair_pair, value, ite_true]
  rw [fieldCode, enterBranch size (validateWidth size W) inside,
    enterBranch size (validateValue size W D) valid]
  change (Code.comp (Scalar.code finishDigit)
    (.comp (Scalar.code (D5.S0.Rewriting.P4OrderedASTTable.scan 0 20))
      (Scalar.code D5.S0.Rewriting.P4OrderedASTTable.start))).evaln ceiling x = _
  rw [evaln_comp_frame, evaln_comp_frame, fieldStartHit bytes w, Option.bind_some]

#print axioms fieldIngress

end Roadmap45.ASTTableCapacity
