import L2LoaderBudget
import L2BoundedReplay
import NormalReadout
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
set_option exponentiation.threshold 4096

namespace Roadmap45.IndexedWindow.NormalReadout

open Nat.Partrec (Code)
open D5.S0.Rewriting
open D5.S0.Computability.WordNetwork
open TypedSKExecutableAcceptance (normalizingTarget)
open TypedSKValueCodec (packInput bitCode)
open P4Radix.Checker.Wide (evaln_comp_frame)
open P4Radix.LoadCheck (Hit B)
open Roadmap45.RandomAccessTape (Window)
open Roadmap45.LoadedCap (subject bits packed)
open L2 (fixture LiveTrace initialWindow)
open private Scalar.code Scalar.value from D5.S0.Rewriting.TypedSKRunCode
open private constant constant_value from SharedROM
open private id_at from LoadedCap

def endpoint : Code := .comp L2.fromOriginal (.pair Code.id (Scalar.code (constant 103493)))

def normalReceipt : Code :=
  .pair (Scalar.code (constant 103493)) (.comp (output 50) (.pair Code.id endpoint))

theorem terminal_bound {last : Word} {final : Window}
    (trace : LiveTrace normalizingTarget.program 103492
      (normalizingTarget.initial fixture).state (L2.initialWindow fixture) last final)
    (halt : RandomAccessTape.IndexedProgram.tick normalizingTarget.program last final = .halt true final) :
    L2.fromOriginal.evaln (2^4096) (packed 103493) = some (frame 5 0 final) := by
  rw [L2.fromOriginal, evaln_comp_frame, packed, L2Input.fixture_withFuel_evaln 103493 le_rfl]
  rw [Option.bind_some]
  have same : bits = fixture := rfl
  rw [same]
  have replayResult := @L2.fixture103493 last final trace halt
  dsimp only [L2.cap, L2.initialWindow] at replayResult
  exact replayResult

private theorem pair_at (p q : Code) (x a b : Nat) (fit : x < 2^4096)
    (left : p.evaln (2^4096) x = some a) (right : q.evaln (2^4096) x = some b) :
    (Code.pair p q).evaln (2^4096) x = some (Nat.pair a b) := by
  have allowed : x ≤ 2^4096-1 := by omega
  rw [show 2^4096 = (2^4096-1)+1 from by decide +kernel, Code.evaln.eq_6]
  simp only [Nat.sub_add_cancel (by decide : 1 ≤ 2^4096), allowed, Option.bind_eq_bind,
    left, right, Option.map_eq_map, Option.map_some]
  rfl

theorem endpoint_exact {last : Word} {final : Window}
    (trace : LiveTrace normalizingTarget.program 103492
      (normalizingTarget.initial fixture).state (L2.initialWindow fixture) last final)
    (halt : RandomAccessTape.IndexedProgram.tick normalizingTarget.program last final = .halt true final) :
    endpoint.evaln (2^4096) subject = some (frame 5 0 final) := by
  have clock := Bounded.fixed (k:=2^4096) (x:=subject) (n:=103493)
    (by unfold Bounded.enough; decide +kernel) (by unfold B; decide +kernel) (by decide)
  rw [Hit, constant_value] at clock
  rw [endpoint, evaln_comp_frame]
  have id : Code.id.evaln (2^4096) subject = some subject := id_at subject (by decide +kernel)
  rw [pair_at _ _ _ _ _ (by decide +kernel) id clock]
  exact terminal_bound trace halt

theorem normal_receipt {last : Word} {final : Window}
    (trace : LiveTrace normalizingTarget.program 103492
      (normalizingTarget.initial fixture).state (L2.initialWindow fixture) last final)
    (halt : RandomAccessTape.IndexedProgram.tick normalizingTarget.program last final = .halt true final)
    (observe : (output 50).evaln (2^4096) (Nat.pair subject (frame 5 0 final)) =
      some (Nat.pair 5 subject)) :
    normalReceipt.evaln (2^4096) subject = some (Nat.pair 103493 (Nat.pair 5 subject)) := by
  have clock := Bounded.fixed (k:=2^4096) (x:=subject) (n:=103493)
    (by unfold Bounded.enough; decide +kernel) (by unfold B; decide +kernel) (by decide)
  rw [Hit, constant_value] at clock
  have id : Code.id.evaln (2^4096) subject = some subject := id_at subject (by decide +kernel)
  have packedOutput := pair_at _ _ _ _ _ (by decide +kernel) id (endpoint_exact trace halt)
  have result : (Code.comp (output 50) (.pair Code.id endpoint)).evaln (2^4096) subject =
      some (Nat.pair 5 subject) := by
    rw [evaln_comp_frame, packedOutput]
    exact observe
  exact pair_at _ _ _ _ _ (by decide +kernel) clock result

#print axioms terminal_bound
#print axioms endpoint_exact
#print axioms normal_receipt
end Roadmap45.IndexedWindow.NormalReadout
