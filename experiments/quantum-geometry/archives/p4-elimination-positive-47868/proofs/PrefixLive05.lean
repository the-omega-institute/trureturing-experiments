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

private theorem move160 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s160.state s160.window = .next s161.state s161.window :=
  checked_step s160 s161 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .right row5_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move161 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s161.state s161.window = .next s162.state s162.window :=
  checked_step s161 s162 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .left row8_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move162 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s162.state s162.window = .next s163.state s163.window :=
  checked_step s162 s163 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .right row17_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move163 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s163.state s163.window = .next s164.state s164.window :=
  checked_step s163 s164 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .right row5_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move164 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s164.state s164.window = .next s165.state s165.window :=
  checked_step s164 s165 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .left row8_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move165 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s165.state s165.window = .next s166.state s166.window :=
  checked_step s165 s166 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .right row17_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move166 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s166.state s166.window = .next s167.state s167.window :=
  checked_step s166 s167 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .right row5_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move167 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s167.state s167.window = .next s168.state s168.window :=
  checked_step s167 s168 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 0 0 .left row8_0
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move168 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s168.state s168.window = .next s169.state s169.window :=
  checked_step s168 s169 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 0 .stay row14_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move169 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s169.state s169.window = .next s170.state s170.window :=
  checked_step s169 s170 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 0 0 .stay row20_0
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move170 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s170.state s170.window = .next s171.state s171.window :=
  checked_step s170 s171 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 0 0 .left row23_0
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move171 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s171.state s171.window = .next s172.state s172.window :=
  checked_step s171 s172 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .stay row26_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move172 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s172.state s172.window = .next s173.state s173.window :=
  checked_step s172 s173 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .left row29_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move173 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s173.state s173.window = .next s174.state s174.window :=
  checked_step s173 s174 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .left row29_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move174 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s174.state s174.window = .next s175.state s175.window :=
  checked_step s174 s175 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .left row29_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move175 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s175.state s175.window = .next s176.state s176.window :=
  checked_step s175 s176 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .left row29_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move176 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s176.state s176.window = .next s177.state s177.window :=
  checked_step s176 s177 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .left row29_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move177 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s177.state s177.window = .next s178.state s178.window :=
  checked_step s177 s178 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row29_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move178 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s178.state s178.window = .next s179.state s179.window :=
  checked_step s178 s179 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move179 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s179.state s179.window = .next s180.state s180.window :=
  checked_step s179 s180 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row29_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move180 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s180.state s180.window = .next s181.state s181.window :=
  checked_step s180 s181 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move181 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s181.state s181.window = .next s182.state s182.window :=
  checked_step s181 s182 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move182 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s182.state s182.window = .next s183.state s183.window :=
  checked_step s182 s183 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row29_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move183 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s183.state s183.window = .next s184.state s184.window :=
  checked_step s183 s184 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move184 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s184.state s184.window = .next s185.state s185.window :=
  checked_step s184 s185 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move185 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s185.state s185.window = .next s186.state s186.window :=
  checked_step s185 s186 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row29_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move186 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s186.state s186.window = .next s187.state s187.window :=
  checked_step s186 s187 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move187 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s187.state s187.window = .next s188.state s188.window :=
  checked_step s187 s188 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row29_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move188 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s188.state s188.window = .next s189.state s189.window :=
  checked_step s188 s189 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move189 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s189.state s189.window = .next s190.state s190.window :=
  checked_step s189 s190 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row29_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move190 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s190.state s190.window = .next s191.state s191.window :=
  checked_step s190 s191 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row29_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move191 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s191.state s191.window = .next s192.state s192.window :=
  checked_step s191 s192 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row29_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

theorem block160 : LiveTrace normalizingTarget.program 32 s160.state s160.window s192.state s192.window :=
  .more move160 (
  .more move161 (
  .more move162 (
  .more move163 (
  .more move164 (
  .more move165 (
  .more move166 (
  .more move167 (
  .more move168 (
  .more move169 (
  .more move170 (
  .more move171 (
  .more move172 (
  .more move173 (
  .more move174 (
  .more move175 (
  .more move176 (
  .more move177 (
  .more move178 (
  .more move179 (
  .more move180 (
  .more move181 (
  .more move182 (
  .more move183 (
  .more move184 (
  .more move185 (
  .more move186 (
  .more move187 (
  .more move188 (
  .more move189 (
  .more move190 (
  .more move191 (
  .zero _ _))))))))))))))))))))))))))))))))

end Roadmap45.NormalPrefixFirstBlock
