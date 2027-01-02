import RawIntroduction
import GoalFrameSequenceGuarded

namespace D5.S0.Rewriting.GuardedRawIntroduction

open TypedSK (Ty)
open TypedSKGoalCodec (encode)
open Nat.Partrec (Code)
open private prepared from RawIntroduction
open private Scalar.code comp_eval pair_eval from D5.S0.Rewriting.TypedSKRunCode

def read : Code := .comp TypeFieldSequenceShell.fields (.pair GoalFrameSequenceGuarded.reader .left)

theorem read_same (raw : Nat) : read.eval raw = TypeFieldSequenceShell.reader.eval raw := by
  rw [read, TypeFieldSequenceShell.reader, comp_eval, comp_eval, pair_eval, pair_eval,
    GoalFrameSequenceGuarded.reader_same]

def code : Code := .comp (Scalar.code prepared) (.pair read .left)

theorem code_same (raw : Nat) : code.eval raw = P4RawIntroduction.code.eval raw := by
  rw [code, P4RawIntroduction.code, comp_eval, comp_eval, pair_eval, pair_eval, read_same]

theorem source_exact (Γ : List Ty) (g : Ty) :
    code.eval (encode Γ g) = P4RawIntroduction.code.eval (encode Γ g) := code_same _

#print axioms read_same
#print axioms code_same
end D5.S0.Rewriting.GuardedRawIntroduction
