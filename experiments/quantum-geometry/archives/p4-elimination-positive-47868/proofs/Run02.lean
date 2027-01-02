import Six03
set_option autoImplicit false
namespace D5.S0.Rewriting.P4Radix.Six
open D5.S0.Computability.WordNetwork
open Nat.Partrec (Code)
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd arg lit inc pred comp pair
  dispatch dispatch_value repeatStep from D5.S0.Rewriting.TypedSKRunCode
open private advance tag advance_value from Six03

/-- A live result retains the last full state. A missing result denotes
a window overflow. Results from terminal ticks stay frozen. -/
def trace (d : Nat) : Nat → Config → Option Outcome
  | 0, c => some (.next c)
  | n+1, c =>
    match clip d (tick table c) with
    | some (.next c') => trace d n c'
    | out => out

private theorem frozen (d tag' q : Nat) (t : Tape) (h : tag' ≠ 0) :
    Scalar.value (advance d) (frame d tag' q t) = frame d tag' q t := by
  simp only [advance, dispatch_value, tag, comp, fst, arg, id_eq, frame, Nat.unpair_pair,
    ite_eq_right h]

private theorem frozenStop (d t : Nat) (h : t ≠ 0) :
    Scalar.value (advance d) (stop t) = stop t :=
  by simp only [advance, dispatch_value, tag, comp, fst, arg, id_eq, stop, Nat.unpair_pair, ite_eq_right h]

private theorem iteration (d n : Nat) (c : Config) (h : fits d c.tape) :
    ((Scalar.value (advance d))^[n]) (start d c) = observe d (trace d n c) := by
  induction n generalizing c with
  | zero => rfl
  | succ n ih =>
    rw [Function.iterate_succ_apply, advance_value d c h, trace]
    cases hs : tick table c with
    | next c' =>
      by_cases ok : fits d c'.tape
      · simp only [clip, ite_eq_left ok, observe]
        exact ih c' ok
      · simp only [clip, ite_eq_right ok, observe]
        exact Function.iterate_fixed (frozenStop d 3 (by decide)) n
    | halt b t =>
      simp only [clip, observe]
      exact Function.iterate_fixed (frozen d _ 0 t (by cases b <;> decide)) n
    | invalid fault =>
      cases fault
      · exact Function.iterate_fixed (frozenStop d 1 (by decide)) n
      · exact Function.iterate_fixed (frozenStop d 2 (by decide)) n

def bounded (d : Nat) : Code := Scalar.code (repeatStep (advance d))

theorem bounded_exact (d n : Nat) (c : Config) (h : fits d c.tape) :
    (bounded d).eval (Nat.pair (start d c) n) = Part.some (observe d (trace d n c)) := by
  rw [bounded, Scalar.correct]
  simp only [repeatStep, Nat.unpair_pair, iteration d n c h]

def rawResult : Outcome → Option (Fault ⊕ (Bool × Tape))
  | .next _ => none
  | .invalid e => some (.inl e)
  | .halt b t => some (.inr (b,t))

theorem source_exact (d n : Nat) (c : Config) (o : Outcome) (h : trace d n c = some o) :
    run table n c = rawResult o := by
  induction n generalizing c with
  | zero => rw [trace] at h; cases h; rfl
  | succ n ih =>
    rw [trace] at h
    rw [run]
    cases hs : tick table c <;> rw [hs] at h
    case next c' =>
      by_cases ok : fits d c'.tape
      · simp only [clip, ite_eq_left ok] at h
        exact ih c' h
      · simp [clip, ok] at h
    case invalid e => cases h; rfl
    case halt b t => cases h; rfl

/-- A sufficient window for all prefixes of this budget. An empty right
side may acquire two represented cells in one move. -/
def room (d n : Nat) (t : Tape) : Prop :=
  t.left.length + n ≤ 2^d ∧ max 1 t.right.length + n ≤ 2^d

private theorem move_room (d n : Nat) (t : Tape) (w : Fin 4) (dir : Direction)
    (h : room d (n+1) t) : room d n (t.update w dir) := by
  unfold room at h ⊢
  cases dir <;> simp only [Tape.update, List.length_cons, List.length_tail] <;> omega

theorem room_trace (d n : Nat) (c : Config) (h : room d n c.tape) :
    ∃ o, trace d n c = some o := by
  induction n generalizing c with
  | zero => exact ⟨_, rfl⟩
  | succ n ih =>
    rw [trace]
    cases hs : tick table c with
    | halt b t => exact ⟨_, rfl⟩
    | invalid e => exact ⟨_, rfl⟩
    | next c' =>
      have r : room d n c'.tape := by
        unfold tick at hs
        split at hs
        · split at hs
          · cases i : table.rom[c.state.val][c.tape.scan.val] with
            | halt b => rw [i] at hs; cases hs
            | move w dir q => rw [i] at hs; cases hs; exact move_room d n _ w dir h
          · cases hs
        · cases hs
      have ok : fits d c'.tape := by unfold fits; unfold room at r; omega
      simp only [clip, ite_eq_left ok]
      exact ih c' r

theorem run_exact (d n : Nat) (c : Config) (h : room d n c.tape) :
    ∃ o, (bounded d).eval (Nat.pair (start d c) n) = Part.some (observe d (some o)) ∧
      run table n c = rawResult o := by
  obtain ⟨o,r⟩ := room_trace d n c h
  have fit : fits d c.tape := by unfold fits; unfold room at h; omega
  exact ⟨o, by rw [bounded_exact d n c fit,r], source_exact d n c o r⟩

#print axioms bounded_exact
#print axioms source_exact
#print axioms run_exact
end D5.S0.Rewriting.P4Radix.Six
