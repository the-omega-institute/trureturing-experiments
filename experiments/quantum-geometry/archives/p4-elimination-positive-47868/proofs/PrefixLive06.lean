import PrefixSnapshots
import PrefixROM00
import PrefixROM01
import PrefixROM02
import PrefixROM03
import PrefixROM04

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalPrefixFirstBlock

open Roadmap45.IndexedWindow.L2 (LiveTrace)
open D5.S0.Rewriting.TypedSKExecutableAcceptance (normalizingTarget)

private theorem move192 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s192.state s192.window = .next s193.state s193.window :=
  checked_step s192 s193 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row29_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move193 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s193.state s193.window = .next s194.state s194.window :=
  checked_step s193 s194 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move194 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s194.state s194.window = .next s195.state s195.window :=
  checked_step s194 s195 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move195 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s195.state s195.window = .next s196.state s196.window :=
  checked_step s195 s196 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move196 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s196.state s196.window = .next s197.state s197.window :=
  checked_step s196 s197 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move197 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s197.state s197.window = .next s198.state s198.window :=
  checked_step s197 s198 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move198 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s198.state s198.window = .next s199.state s199.window :=
  checked_step s198 s199 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move199 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s199.state s199.window = .next s200.state s200.window :=
  checked_step s199 s200 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move200 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s200.state s200.window = .next s201.state s201.window :=
  checked_step s200 s201 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move201 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s201.state s201.window = .next s202.state s202.window :=
  checked_step s201 s202 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move202 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s202.state s202.window = .next s203.state s203.window :=
  checked_step s202 s203 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move203 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s203.state s203.window = .next s204.state s204.window :=
  checked_step s203 s204 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row29_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move204 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s204.state s204.window = .next s205.state s205.window :=
  checked_step s204 s205 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row29_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move205 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s205.state s205.window = .next s206.state s206.window :=
  checked_step s205 s206 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row29_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move206 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s206.state s206.window = .next s207.state s207.window :=
  checked_step s206 s207 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row29_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move207 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s207.state s207.window = .next s208.state s208.window :=
  checked_step s207 s208 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move208 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s208.state s208.window = .next s209.state s209.window :=
  checked_step s208 s209 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move209 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s209.state s209.window = .next s210.state s210.window :=
  checked_step s209 s210 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move210 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s210.state s210.window = .next s211.state s211.window :=
  checked_step s210 s211 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move211 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s211.state s211.window = .next s212.state s212.window :=
  checked_step s211 s212 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move212 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s212.state s212.window = .next s213.state s213.window :=
  checked_step s212 s213 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move213 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s213.state s213.window = .next s214.state s214.window :=
  checked_step s213 s214 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row29_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move214 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s214.state s214.window = .next s215.state s215.window :=
  checked_step s214 s215 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move215 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s215.state s215.window = .next s216.state s216.window :=
  checked_step s215 s216 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move216 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s216.state s216.window = .next s217.state s217.window :=
  checked_step s216 s217 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move217 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s217.state s217.window = .next s218.state s218.window :=
  checked_step s217 s218 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move218 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s218.state s218.window = .next s219.state s219.window :=
  checked_step s218 s219 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move219 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s219.state s219.window = .next s220.state s220.window :=
  checked_step s219 s220 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move220 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s220.state s220.window = .next s221.state s221.window :=
  checked_step s220 s221 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move221 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s221.state s221.window = .next s222.state s222.window :=
  checked_step s221 s222 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move222 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s222.state s222.window = .next s223.state s223.window :=
  checked_step s222 s223 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move223 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s223.state s223.window = .next s224.state s224.window :=
  checked_step s223 s224 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

theorem block192 : LiveTrace normalizingTarget.program 32 s192.state s192.window s224.state s224.window :=
  .more move192 (
  .more move193 (
  .more move194 (
  .more move195 (
  .more move196 (
  .more move197 (
  .more move198 (
  .more move199 (
  .more move200 (
  .more move201 (
  .more move202 (
  .more move203 (
  .more move204 (
  .more move205 (
  .more move206 (
  .more move207 (
  .more move208 (
  .more move209 (
  .more move210 (
  .more move211 (
  .more move212 (
  .more move213 (
  .more move214 (
  .more move215 (
  .more move216 (
  .more move217 (
  .more move218 (
  .more move219 (
  .more move220 (
  .more move221 (
  .more move222 (
  .more move223 (
  .zero _ _))))))))))))))))))))))))))))))))

end Roadmap45.NormalPrefixFirstBlock
