import K2Cut
import NormalMoveCertificate
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false

namespace Roadmap45.CheckerPrefix

open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSKExecutableAcceptance (checkingTarget)
open RandomAccessTape (Window IndexedAdvances)
open NormalPathWitness (window_eq_of_full_tape)
open private key entry stepAt from K2Edges
open private original candidate from D5.S0.Rewriting.TypedSKCheckNetwork

structure Move where
  source : Fin 4008
  scanned : Fin 4
  written : Fin 4
  direction : Direction
  target : Fin 4008

def Move.Valid (m : Move) : Prop :=
  checkingTarget.program.rom[m.source.val][m.scanned.val] = .move m.written m.direction m.target

theorem rom (m : Move)
    (h : key (match
      (original.code
        (candidate.representative m.source)
        (symbolOfCode m.scanned)).mapState candidate.image with
      | .halt b => .halt b
      | .step v d q => .move (symbolCode v) (encodeDirection d) q) =
        key (.move m.written m.direction m.target)) : m.Valid :=
  entry m.source m.scanned m.written m.direction m.target h

abbrev Snapshot := Fin 4008 × Nat × List Word × List Word
def Snapshot.state (s : Snapshot) : Word := Fin.castLE (by decide : 4008 ≤ 4096) s.1
def Snapshot.head (s : Snapshot) : Nat := s.2.1
def Snapshot.tape (s : Snapshot) : Tape := ⟨s.2.2.1,s.2.2.2⟩
def Snapshot.window (s : Snapshot) : Window := Window.place s.tape 256 s.head

def Snapshot.Fits (s : Snapshot) : Prop :=
  s.tape.left.length ≤ s.head ∧ s.head + s.tape.right.length ≤ 256

instance (s : Snapshot) : Decidable s.Fits := by unfold Snapshot.Fits; infer_instance

def headAfter (head : Nat) : Direction → Nat
  | .left => head-1
  | .stay => head
  | .right => head+1

def roomAt (head : Nat) : Direction → Prop
  | .left => 0 < head ∧ head < 256
  | .stay | .right => head < 256

instance (head : Nat) (dir : Direction) : Decidable (roomAt head dir) := by
  cases dir <;> unfold roomAt <;> infer_instance

def Snapshot.after (s : Snapshot) (m : Move) : Snapshot :=
  let t := s.tape.update m.written m.direction
  (m.target,headAfter s.head m.direction,t.left,t.right)

def admissible (s : Snapshot) (m : Move) : Prop :=
  s.1 = m.source ∧ s.tape.scan.val = m.scanned.val ∧
    s.Fits ∧ roomAt s.head m.direction ∧ (s.after m).Fits

instance (s : Snapshot) (m : Move) : Decidable (admissible s m) := by
  unfold admissible
  infer_instance

def check (s : Snapshot) (ms : List Move) : Option Snapshot :=
  match ms with
  | [] => some s
  | m :: tail => if admissible s m then check (s.after m) tail else none

private theorem tick_at (s : Snapshot) (m : Move) (h : admissible s m) (row : m.Valid) :
    RandomAccessTape.tick checkingTarget.program s.state s.window =
      .next (s.after m).state (s.after m).window := by
  obtain ⟨state, scanned, source, room, target⟩ := h
  have ai := Window.place_invariant s.tape 256 s.head source.1 source.2
  have bi := Window.place_invariant (s.after m).tape 256 (s.after m).head target.1 target.2
  have room' : s.window.Room m.direction := by
    cases e : m.direction <;> simpa [roomAt, e, Snapshot.window, Window.Room, Window.place] using room
  have scanned' : s.window.scan.val = m.scanned.val := by
    rw [Window.scan_exact]
    unfold Snapshot.window
    rw [Window.place_exact _ _ _ source.1 source.2]
    exact scanned
  have head : (s.window.move m.written m.direction).pos = (s.after m).window.pos := by
    cases e : m.direction <;>
      simp [e, Snapshot.after, Snapshot.head, Snapshot.window, Window.place, Window.move, headAfter]
  have cap : (s.window.move m.written m.direction).cells.size = (s.after m).window.cells.size := by
    rw [Window.capacity_exact]
    simp [Snapshot.window, Window.place]
  have tape : (s.window.move m.written m.direction).toTape = (s.after m).window.toTape := by
    rw [Window.move_exact s.window m.written m.direction ai room']
    unfold Snapshot.window
    rw [Window.place_exact _ _ _ source.1 source.2, Window.place_exact _ _ _ target.1 target.2]
    rfl
  have same := window_eq_of_full_tape (Window.move_invariant _ _ _ ai room') bi head cap tape
  have q : s.state.val < 4008 := s.1.isLt
  have atState : checkingTarget.program.rom[s.state.val][m.scanned.val] =
      .move m.written m.direction m.target := by
    unfold Move.Valid at row
    have eq : s.state.val = m.source.val := congrArg Fin.val state
    simpa only [eq] using row
  have step := stepAt checkingTarget.program s.window s.state m.scanned
    m.written m.direction m.target q scanned' room' atState
  change s.window.move m.written m.direction = (s.after m).window at same
  rw [same] at step
  exact step

theorem checked (s t : Snapshot) (ms : List Move)
    (rows : ∀ m ∈ ms, m.Valid) (run : check s ms = some t) :
    IndexedAdvances checkingTarget.program ms.length s.state s.window t.state t.window := by
  induction ms generalizing s with
  | nil =>
    change some s = some t at run
    cases run
    exact .zero _ _
  | cons m tail ih =>
    by_cases good : admissible s m
    · have next : check (s.after m) tail = some t := by simpa [check, good] using run
      exact .more (tick_at s m good (rows m (List.mem_cons_self ..)))
        (ih (s.after m) (fun a ha => rows a (List.mem_cons_of_mem m ha)) next)
    · simp [check, good] at run

theorem append {p : Program 4008} {n m : Nat} {q r s : Word} {w x y : Window}
    (a : IndexedAdvances p n q w r x) (b : IndexedAdvances p m r x s y) :
    IndexedAdvances p (n+m) q w s y := by
  induction a with
  | zero => simpa only [Nat.zero_add] using b
  | @more n q q' r w w' x step rest ih =>
    rw [Nat.succ_add]
    exact .more step (ih b)

#print axioms rom
#print axioms checked
#print axioms append
end Roadmap45.CheckerPrefix
