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

private theorem move224 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s224.state s224.window = .next s225.state s225.window :=
  checked_step s224 s225 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row29_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move225 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s225.state s225.window = .next s226.state s226.window :=
  checked_step s225 s226 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row29_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move226 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s226.state s226.window = .next s227.state s227.window :=
  checked_step s226 s227 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .left row29_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move227 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s227.state s227.window = .next s228.state s228.window :=
  checked_step s227 s228 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 0 0 .right row29_0
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move228 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s228.state s228.window = .next s229.state s229.window :=
  checked_step s228 s229 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .stay row32_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move229 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s229.state s229.window = .next s230.state s230.window :=
  checked_step s229 s230 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .stay row35_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move230 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s230.state s230.window = .next s231.state s231.window :=
  checked_step s230 s231 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .right row40_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move231 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s231.state s231.window = .next s232.state s232.window :=
  checked_step s231 s232 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .stay row45_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move232 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s232.state s232.window = .next s233.state s233.window :=
  checked_step s232 s233 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .stay row56_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move233 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s233.state s233.window = .next s234.state s234.window :=
  checked_step s233 s234 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row64_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move234 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s234.state s234.window = .next s235.state s235.window :=
  checked_step s234 s235 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row72_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move235 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s235.state s235.window = .next s236.state s236.window :=
  checked_step s235 s236 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 1 .right row90_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move236 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s236.state s236.window = .next s237.state s237.window :=
  checked_step s236 s237 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row64_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move237 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s237.state s237.window = .next s238.state s238.window :=
  checked_step s237 s238 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row72_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move238 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s238.state s238.window = .next s239.state s239.window :=
  checked_step s238 s239 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row90_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move239 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s239.state s239.window = .next s240.state s240.window :=
  checked_step s239 s240 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row64_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move240 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s240.state s240.window = .next s241.state s241.window :=
  checked_step s240 s241 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row72_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move241 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s241.state s241.window = .next s242.state s242.window :=
  checked_step s241 s242 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row90_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move242 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s242.state s242.window = .next s243.state s243.window :=
  checked_step s242 s243 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row64_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move243 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s243.state s243.window = .next s244.state s244.window :=
  checked_step s243 s244 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row72_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move244 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s244.state s244.window = .next s245.state s245.window :=
  checked_step s244 s245 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row90_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move245 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s245.state s245.window = .next s246.state s246.window :=
  checked_step s245 s246 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row64_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move246 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s246.state s246.window = .next s247.state s247.window :=
  checked_step s246 s247 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row72_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move247 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s247.state s247.window = .next s248.state s248.window :=
  checked_step s247 s248 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row90_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move248 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s248.state s248.window = .next s249.state s249.window :=
  checked_step s248 s249 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row64_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move249 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s249.state s249.window = .next s250.state s250.window :=
  checked_step s249 s250 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row72_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move250 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s250.state s250.window = .next s251.state s251.window :=
  checked_step s250 s251 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row90_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move251 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s251.state s251.window = .next s252.state s252.window :=
  checked_step s251 s252 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row64_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move252 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s252.state s252.window = .next s253.state s253.window :=
  checked_step s252 s253 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row72_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move253 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s253.state s253.window = .next s254.state s254.window :=
  checked_step s253 s254 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row90_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move254 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s254.state s254.window = .next s255.state s255.window :=
  checked_step s254 s255 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row64_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move255 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s255.state s255.window = .next s256.state s256.window :=
  checked_step s255 s256 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row72_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

theorem block224 : LiveTrace normalizingTarget.program 32 s224.state s224.window s256.state s256.window :=
  .more move224 (
  .more move225 (
  .more move226 (
  .more move227 (
  .more move228 (
  .more move229 (
  .more move230 (
  .more move231 (
  .more move232 (
  .more move233 (
  .more move234 (
  .more move235 (
  .more move236 (
  .more move237 (
  .more move238 (
  .more move239 (
  .more move240 (
  .more move241 (
  .more move242 (
  .more move243 (
  .more move244 (
  .more move245 (
  .more move246 (
  .more move247 (
  .more move248 (
  .more move249 (
  .more move250 (
  .more move251 (
  .more move252 (
  .more move253 (
  .more move254 (
  .more move255 (
  .zero _ _))))))))))))))))))))))))))))))))

end Roadmap45.NormalPrefixFirstBlock
