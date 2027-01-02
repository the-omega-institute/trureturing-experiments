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

private theorem move032 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s032.state s032.window = .next s033.state s033.window :=
  checked_step s032 s033 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move033 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s033.state s033.window = .next s034.state s034.window :=
  checked_step s033 s034 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move034 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s034.state s034.window = .next s035.state s035.window :=
  checked_step s034 s035 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move035 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s035.state s035.window = .next s036.state s036.window :=
  checked_step s035 s036 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move036 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s036.state s036.window = .next s037.state s037.window :=
  checked_step s036 s037 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move037 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s037.state s037.window = .next s038.state s038.window :=
  checked_step s037 s038 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move038 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s038.state s038.window = .next s039.state s039.window :=
  checked_step s038 s039 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move039 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s039.state s039.window = .next s040.state s040.window :=
  checked_step s039 s040 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move040 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s040.state s040.window = .next s041.state s041.window :=
  checked_step s040 s041 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move041 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s041.state s041.window = .next s042.state s042.window :=
  checked_step s041 s042 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row8_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move042 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s042.state s042.window = .next s043.state s043.window :=
  checked_step s042 s043 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 2 .right row16_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move043 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s043.state s043.window = .next s044.state s044.window :=
  checked_step s043 s044 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row5_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move044 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s044.state s044.window = .next s045.state s045.window :=
  checked_step s044 s045 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move045 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s045.state s045.window = .next s046.state s046.window :=
  checked_step s045 s046 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 1 .right row15_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move046 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s046.state s046.window = .next s047.state s047.window :=
  checked_step s046 s047 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move047 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s047.state s047.window = .next s048.state s048.window :=
  checked_step s047 s048 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move048 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s048.state s048.window = .next s049.state s049.window :=
  checked_step s048 s049 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move049 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s049.state s049.window = .next s050.state s050.window :=
  checked_step s049 s050 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move050 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s050.state s050.window = .next s051.state s051.window :=
  checked_step s050 s051 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move051 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s051.state s051.window = .next s052.state s052.window :=
  checked_step s051 s052 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move052 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s052.state s052.window = .next s053.state s053.window :=
  checked_step s052 s053 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move053 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s053.state s053.window = .next s054.state s054.window :=
  checked_step s053 s054 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move054 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s054.state s054.window = .next s055.state s055.window :=
  checked_step s054 s055 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move055 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s055.state s055.window = .next s056.state s056.window :=
  checked_step s055 s056 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move056 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s056.state s056.window = .next s057.state s057.window :=
  checked_step s056 s057 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move057 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s057.state s057.window = .next s058.state s058.window :=
  checked_step s057 s058 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move058 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s058.state s058.window = .next s059.state s059.window :=
  checked_step s058 s059 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move059 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s059.state s059.window = .next s060.state s060.window :=
  checked_step s059 s060 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move060 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s060.state s060.window = .next s061.state s061.window :=
  checked_step s060 s061 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move061 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s061.state s061.window = .next s062.state s062.window :=
  checked_step s061 s062 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move062 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s062.state s062.window = .next s063.state s063.window :=
  checked_step s062 s063 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row8_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move063 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s063.state s063.window = .next s064.state s064.window :=
  checked_step s063 s064 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 2 .right row16_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

theorem block032 : LiveTrace normalizingTarget.program 32 s032.state s032.window s064.state s064.window :=
  .more move032 (
  .more move033 (
  .more move034 (
  .more move035 (
  .more move036 (
  .more move037 (
  .more move038 (
  .more move039 (
  .more move040 (
  .more move041 (
  .more move042 (
  .more move043 (
  .more move044 (
  .more move045 (
  .more move046 (
  .more move047 (
  .more move048 (
  .more move049 (
  .more move050 (
  .more move051 (
  .more move052 (
  .more move053 (
  .more move054 (
  .more move055 (
  .more move056 (
  .more move057 (
  .more move058 (
  .more move059 (
  .more move060 (
  .more move061 (
  .more move062 (
  .more move063 (
  .zero _ _))))))))))))))))))))))))))))))))

end Roadmap45.NormalPrefixFirstBlock
