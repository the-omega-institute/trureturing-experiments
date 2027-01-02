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

private theorem move000 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s000.state s000.window = .next s001.state s001.window :=
  checked_step s000 s001 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .stay row0_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move001 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s001.state s001.window = .next s002.state s002.window :=
  checked_step s001 s002 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 3 3 .right row1_3
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move002 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s002.state s002.window = .next s003.state s003.window :=
  checked_step s002 s003 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .stay row2_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move003 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s003.state s003.window = .next s004.state s004.window :=
  checked_step s003 s004 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .stay row3_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move004 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s004.state s004.window = .next s005.state s005.window :=
  checked_step s004 s005 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row5_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move005 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s005.state s005.window = .next s006.state s006.window :=
  checked_step s005 s006 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row8_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move006 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s006.state s006.window = .next s007.state s007.window :=
  checked_step s006 s007 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row16_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move007 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s007.state s007.window = .next s008.state s008.window :=
  checked_step s007 s008 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row5_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move008 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s008.state s008.window = .next s009.state s009.window :=
  checked_step s008 s009 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move009 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s009.state s009.window = .next s010.state s010.window :=
  checked_step s009 s010 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 1 .right row15_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move010 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s010.state s010.window = .next s011.state s011.window :=
  checked_step s010 s011 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move011 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s011.state s011.window = .next s012.state s012.window :=
  checked_step s011 s012 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move012 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s012.state s012.window = .next s013.state s013.window :=
  checked_step s012 s013 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move013 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s013.state s013.window = .next s014.state s014.window :=
  checked_step s013 s014 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move014 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s014.state s014.window = .next s015.state s015.window :=
  checked_step s014 s015 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move015 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s015.state s015.window = .next s016.state s016.window :=
  checked_step s015 s016 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move016 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s016.state s016.window = .next s017.state s017.window :=
  checked_step s016 s017 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move017 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s017.state s017.window = .next s018.state s018.window :=
  checked_step s017 s018 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move018 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s018.state s018.window = .next s019.state s019.window :=
  checked_step s018 s019 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move019 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s019.state s019.window = .next s020.state s020.window :=
  checked_step s019 s020 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move020 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s020.state s020.window = .next s021.state s021.window :=
  checked_step s020 s021 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move021 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s021.state s021.window = .next s022.state s022.window :=
  checked_step s021 s022 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move022 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s022.state s022.window = .next s023.state s023.window :=
  checked_step s022 s023 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move023 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s023.state s023.window = .next s024.state s024.window :=
  checked_step s023 s024 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move024 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s024.state s024.window = .next s025.state s025.window :=
  checked_step s024 s025 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move025 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s025.state s025.window = .next s026.state s026.window :=
  checked_step s025 s026 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move026 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s026.state s026.window = .next s027.state s027.window :=
  checked_step s026 s027 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move027 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s027.state s027.window = .next s028.state s028.window :=
  checked_step s027 s028 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move028 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s028.state s028.window = .next s029.state s029.window :=
  checked_step s028 s029 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move029 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s029.state s029.window = .next s030.state s030.window :=
  checked_step s029 s030 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move030 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s030.state s030.window = .next s031.state s031.window :=
  checked_step s030 s031 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move031 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s031.state s031.window = .next s032.state s032.window :=
  checked_step s031 s032 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

theorem block000 : LiveTrace normalizingTarget.program 32 s000.state s000.window s032.state s032.window :=
  .more move000 (
  .more move001 (
  .more move002 (
  .more move003 (
  .more move004 (
  .more move005 (
  .more move006 (
  .more move007 (
  .more move008 (
  .more move009 (
  .more move010 (
  .more move011 (
  .more move012 (
  .more move013 (
  .more move014 (
  .more move015 (
  .more move016 (
  .more move017 (
  .more move018 (
  .more move019 (
  .more move020 (
  .more move021 (
  .more move022 (
  .more move023 (
  .more move024 (
  .more move025 (
  .more move026 (
  .more move027 (
  .more move028 (
  .more move029 (
  .more move030 (
  .more move031 (
  .zero _ _))))))))))))))))))))))))))))))))

end Roadmap45.NormalPrefixFirstBlock
