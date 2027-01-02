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

private theorem move128 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s128.state s128.window = .next s129.state s129.window :=
  checked_step s128 s129 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move129 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s129.state s129.window = .next s130.state s130.window :=
  checked_step s129 s130 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 1 .right row15_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move130 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s130.state s130.window = .next s131.state s131.window :=
  checked_step s130 s131 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move131 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s131.state s131.window = .next s132.state s132.window :=
  checked_step s131 s132 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move132 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s132.state s132.window = .next s133.state s133.window :=
  checked_step s132 s133 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move133 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s133.state s133.window = .next s134.state s134.window :=
  checked_step s133 s134 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move134 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s134.state s134.window = .next s135.state s135.window :=
  checked_step s134 s135 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row8_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move135 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s135.state s135.window = .next s136.state s136.window :=
  checked_step s135 s136 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 2 .right row16_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move136 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s136.state s136.window = .next s137.state s137.window :=
  checked_step s136 s137 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row5_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move137 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s137.state s137.window = .next s138.state s138.window :=
  checked_step s137 s138 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move138 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s138.state s138.window = .next s139.state s139.window :=
  checked_step s138 s139 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 1 .right row15_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move139 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s139.state s139.window = .next s140.state s140.window :=
  checked_step s139 s140 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move140 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s140.state s140.window = .next s141.state s141.window :=
  checked_step s140 s141 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move141 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s141.state s141.window = .next s142.state s142.window :=
  checked_step s141 s142 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move142 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s142.state s142.window = .next s143.state s143.window :=
  checked_step s142 s143 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move143 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s143.state s143.window = .next s144.state s144.window :=
  checked_step s143 s144 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row8_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move144 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s144.state s144.window = .next s145.state s145.window :=
  checked_step s144 s145 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 2 .right row16_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move145 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s145.state s145.window = .next s146.state s146.window :=
  checked_step s145 s146 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row5_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move146 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s146.state s146.window = .next s147.state s147.window :=
  checked_step s146 s147 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move147 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s147.state s147.window = .next s148.state s148.window :=
  checked_step s147 s148 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 1 .right row15_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move148 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s148.state s148.window = .next s149.state s149.window :=
  checked_step s148 s149 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move149 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s149.state s149.window = .next s150.state s150.window :=
  checked_step s149 s150 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row8_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move150 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s150.state s150.window = .next s151.state s151.window :=
  checked_step s150 s151 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 2 .right row16_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move151 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s151.state s151.window = .next s152.state s152.window :=
  checked_step s151 s152 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row5_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move152 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s152.state s152.window = .next s153.state s153.window :=
  checked_step s152 s153 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .left row8_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move153 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s153.state s153.window = .next s154.state s154.window :=
  checked_step s153 s154 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 3 .right row17_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move154 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s154.state s154.window = .next s155.state s155.window :=
  checked_step s154 s155 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .right row5_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move155 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s155.state s155.window = .next s156.state s156.window :=
  checked_step s155 s156 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .left row8_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move156 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s156.state s156.window = .next s157.state s157.window :=
  checked_step s156 s157 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .right row17_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move157 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s157.state s157.window = .next s158.state s158.window :=
  checked_step s157 s158 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .right row5_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move158 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s158.state s158.window = .next s159.state s159.window :=
  checked_step s158 s159 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .left row8_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move159 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s159.state s159.window = .next s160.state s160.window :=
  checked_step s159 s160 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .right row17_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

theorem block128 : LiveTrace normalizingTarget.program 32 s128.state s128.window s160.state s160.window :=
  .more move128 (
  .more move129 (
  .more move130 (
  .more move131 (
  .more move132 (
  .more move133 (
  .more move134 (
  .more move135 (
  .more move136 (
  .more move137 (
  .more move138 (
  .more move139 (
  .more move140 (
  .more move141 (
  .more move142 (
  .more move143 (
  .more move144 (
  .more move145 (
  .more move146 (
  .more move147 (
  .more move148 (
  .more move149 (
  .more move150 (
  .more move151 (
  .more move152 (
  .more move153 (
  .more move154 (
  .more move155 (
  .more move156 (
  .more move157 (
  .more move158 (
  .more move159 (
  .zero _ _))))))))))))))))))))))))))))))))

end Roadmap45.NormalPrefixFirstBlock
