import IdentityRawFrame
import StreamJoin

set_option autoImplicit false
namespace D5.S0.Rewriting.IdentityRawFrame

open TypedSK (Ty identity)
open TypedSKCodec (encodeInput)
open TypedSKValueCodec (bitCode)
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit fst snd comp pred
  guarded dispatch dispatch_value comp_eval from D5.S0.Rewriting.TypedSKRunCode
open private literal literal_value from StreamJoin
open private comp_value from CheckedCompact
open private atomBits assembly atom_exact from IdentityFrameBuild
open private route emit from IdentityRawFrame
open private typeLeft from ProofTermIngress

private def frame (n : Nat) : Nat := bitCode (encodeInput [] (identity (.atom n)))

private def chooseAtom : Nat → Nat → Scalar
  | 0, _ => comp assembly (comp atomBits arg)
  | k+1, base =>
    let rest := (List.replicate base pred).foldl (fun pre step => comp step pre) arg
    dispatch rest (literal 8 (frame base)) (chooseAtom k (base+1))

private theorem down (base n : Nat) :
    Scalar.value ((List.replicate base pred).foldl (fun pre step => comp step pre) arg) n =
      n - base := by
  have step (f : Scalar) : Scalar.value (comp pred f) n = Scalar.value f n - 1 := by
    rw [comp_value]
    rfl
  suffices aux : ∀ size (init : Scalar),
      Scalar.value ((List.replicate size pred).foldl
        (fun pre step => comp step pre) init) n = Scalar.value init n - size by
    exact aux base arg
  intro count
  induction count with
  | zero => intro init; simp
  | succ count ih =>
    intro init
    simp only [List.replicate_succ, List.foldl_cons, ih, step, Nat.sub_sub, Nat.add_comm]

private theorem fast_exact (size base n : Nat) (valid : base ≤ n) :
    Scalar.value (chooseAtom size base) n = frame n := by
  induction size generalizing base with
  | zero =>
    simp [chooseAtom, frame, comp_value, arg, atom_exact, IdentityFrameBuild.assemble_exact]
  | succ k ih =>
    simp only [chooseAtom, dispatch_value, down]
    by_cases e : base = n
    · subst n
      simp only [Nat.sub_self, ite_true, literal_value]
    · have strict : base < n := Nat.lt_of_le_of_ne valid e
      rw [ite_eq_right (by omega)]
      exact ih (base+1) (by omega)

private def fasterEmitter : Scalar := comp (chooseAtom 8 0) (comp snd typeLeft)

private theorem emitter_eq : Scalar.value fasterEmitter = Scalar.value emit := by
  funext n
  simp only [fasterEmitter, emit, comp_value, fast_exact _ _ _ (Nat.zero_le _),
    atom_exact, IdentityFrameBuild.assemble_exact, frame]

def smallRawFrame : Nat.Partrec.Code := .comp (Scalar.code (route fasterEmitter)) GuardedRawIntroduction.read

theorem same_eval (n : Nat) : smallRawFrame.eval n = rawFrame.eval n := by
  rw [smallRawFrame, rawFrame, comp_eval, comp_eval]
  apply congrArg (fun f : Nat → Part Nat => (GuardedRawIntroduction.read.eval n).bind f)
  funext pkt
  rw [Scalar.correct, Scalar.correct]
  simp only [route, dispatch_value, emitter_eq]

#print axioms same_eval
end D5.S0.Rewriting.IdentityRawFrame
