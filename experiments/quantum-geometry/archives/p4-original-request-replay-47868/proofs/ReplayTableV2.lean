import PreparedRulesV2

set_option autoImplicit false
namespace Roadmap45.TermTable

open D5.S0.Rewriting
open TypedSK (Ty Term)
open TypedSKProofSearch (Entry State)
open P4ProofTermAST (term)
open P4Reindex (result)
open Nat.Partrec (Code)
open private replay recover from D5.S0.Rewriting.TypedSKProofEvidence
open private stage recover_value from PreparedRulesV2
open private Scalar Scalar.code Scalar.value Scalar.correct lit fst snd comp pair arg
  dispatch dispatch_value repeatStep from D5.S0.Rewriting.TypedSKRunCode

/-- Head of the queue is the oldest entry, which must be replayed first. -/
def job (u : List Ty) (e : Entry) : Nat := Nat.pair (key e.1) (argument u e)
def queue (u : List Ty) (es : List Entry) : Nat :=
  es.foldl (fun tail e => Nat.pair (Nat.pair 1 (job u e)) tail) 0

private def encoded : Option Table → Nat
  | none => 0
  | some ts => Nat.pair 1 (pack ts)

private def first (x : Scalar) := comp fst x
private def second (x : Scalar) := comp snd x
private def active := fst
private def pending := second active
private def data := second (first active)
private def saved := second snd
private def answer := comp stage (pair saved (second data))
private def row := pair (first data) (second answer)
private def appendRow := pair (lit 1) (pair (lit 1) (pair row saved))

private def step : Scalar :=
  dispatch active arg (dispatch snd (pair pending (lit 0))
    (pair pending (dispatch answer (lit 0) appendRow)))

private theorem stopped (j p : Nat) (ne : Nat.pair j p ≠ 0) :
    Scalar.value step (Nat.pair (Nat.pair j p) 0) = Nat.pair p 0 := by
  simp [step, active, pending, second, comp, dispatch_value, ne, fst, snd, arg, pair, lit]

private theorem done (out : Nat) :
    Scalar.value step (Nat.pair 0 out) = Nat.pair 0 out := by
  simp [step, active, dispatch_value, fst, arg]

private theorem step_exact (u : List Ty) (e : Entry) (p : Nat) (rows : Table) :
    Scalar.value step (Nat.pair (Nat.pair (Nat.pair 1 (job u e)) p) (encoded (some rows))) =
      Nat.pair p (encoded (do return (e.1, ← recover u rows e) :: rows)) := by
  have activeNe : Nat.pair (Nat.pair 1 (job u e)) p ≠ 0 :=
    Nat.ne_of_gt ((Nat.left_le_pair 1 _).trans (Nat.left_le_pair _ _))
  change Nat.pair (Nat.pair 1 (Nat.pair (key e.1) (argument u e))) p ≠ 0 at activeNe
  have savedNe : Nat.pair 1 (pack rows) ≠ 0 := Nat.ne_of_gt (Nat.left_le_pair _ _)
  have h := recover_value u rows e
  change Scalar.value stage (Nat.pair (pack rows) (argument u e)) = _ at h
  simp only [step, active, dispatch_value, fst, snd, encoded, Nat.unpair_pair,
    activeNe, savedNe, ite_false, pair, pending, appendRow, answer, row, first,
    second, data, saved, comp, job, h, lit]
  cases found : recover u rows e with
  | none => simp [result]
  | some t =>
    have positive : Nat.pair 1 (term t) ≠ 0 := Nat.ne_of_gt (Nat.left_le_pair _ _)
    simp [result, positive, pack]

private def reverseQueue (u : List Ty) : List Entry → Nat → Nat
  | [], rest => rest
  | e :: es, rest => reverseQueue u es (Nat.pair (Nat.pair 1 (job u e)) rest)

private theorem queue_eq (u : List Ty) (es : List Entry) (rest : Nat) :
    es.foldl (fun tail e => Nat.pair (Nat.pair 1 (job u e)) tail) rest =
      reverseQueue u es rest := by
  induction es generalizing rest with
  | nil => rfl
  | cons e es ih => exact ih _

private theorem play (u : List Ty) (es : List Entry) (rest : Nat) :
    (Scalar.value step)^[es.length] (Nat.pair (reverseQueue u es rest) (encoded (some []))) =
      Nat.pair rest (encoded (replay u es)) := by
  induction es generalizing rest with
  | nil => rfl
  | cons e es ih =>
    rw [reverseQueue, List.length_cons, Function.iterate_succ_apply', ih, replay]
    cases replay u es with
    | none => exact stopped _ _ (Nat.ne_of_gt ((Nat.left_le_pair 1 _).trans (Nat.left_le_pair _ _)))
    | some rows => exact step_exact u e rest rows

private theorem queue_bound (u : List Ty) (es : List Entry) (rest : Nat) :
    es.length + rest ≤ reverseQueue u es rest := by
  induction es generalizing rest with
  | nil => simp [reverseQueue]
  | cons e es ih =>
    have h := Nat.add_le_pair (Nat.pair 1 (job u e)) rest
    have a := Nat.left_le_pair 1 (job u e)
    rw [reverseQueue, List.length_cons]
    exact Nat.le_trans (by omega) (ih _)

private def run : Scalar :=
  comp snd (comp (repeatStep step) (pair (pair arg (lit (encoded (some [])))) arg))

def replayCode : Code := Scalar.code run

theorem replay_exact (u : List Ty) (es : List Entry) :
    replayCode.eval (queue u es) = Part.some (encoded (replay u es)) := by
  have more : es.length ≤ queue u es := by
    simpa [queue, queue_eq] using queue_bound u es 0
  obtain ⟨extra, length⟩ := Nat.exists_eq_add_of_le more
  rw [replayCode, Scalar.correct]
  simp only [run, comp, pair, arg, id_eq, lit, snd, repeatStep, Nat.unpair_pair]
  have h := play u es 0
  rw [← queue_eq] at h
  change (Scalar.value step)^[es.length] (Nat.pair (queue u es) (encoded (some []))) = _ at h
  have split : (Scalar.value step)^[queue u es] =
      (Scalar.value step)^[extra] ∘ (Scalar.value step)^[es.length] := by
    rw [length, Nat.add_comm es.length extra, Function.iterate_add]
  rw [split, Function.comp_apply, h, Function.iterate_fixed (done _), Nat.unpair_pair]

#print axioms replay_exact
end Roadmap45.TermTable
