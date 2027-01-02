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

private theorem move096 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s096.state s096.window = .next s097.state s097.window :=
  checked_step s096 s097 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move097 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s097.state s097.window = .next s098.state s098.window :=
  checked_step s097 s098 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move098 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s098.state s098.window = .next s099.state s099.window :=
  checked_step s098 s099 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move099 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s099.state s099.window = .next s100.state s100.window :=
  checked_step s099 s100 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move100 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s100.state s100.window = .next s101.state s101.window :=
  checked_step s100 s101 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move101 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s101.state s101.window = .next s102.state s102.window :=
  checked_step s101 s102 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move102 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s102.state s102.window = .next s103.state s103.window :=
  checked_step s102 s103 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move103 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s103.state s103.window = .next s104.state s104.window :=
  checked_step s103 s104 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move104 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s104.state s104.window = .next s105.state s105.window :=
  checked_step s104 s105 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row8_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move105 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s105.state s105.window = .next s106.state s106.window :=
  checked_step s105 s106 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 2 .right row16_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move106 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s106.state s106.window = .next s107.state s107.window :=
  checked_step s106 s107 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row5_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move107 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s107.state s107.window = .next s108.state s108.window :=
  checked_step s107 s108 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row8_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move108 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s108.state s108.window = .next s109.state s109.window :=
  checked_step s108 s109 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row16_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move109 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s109.state s109.window = .next s110.state s110.window :=
  checked_step s109 s110 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row5_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move110 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s110.state s110.window = .next s111.state s111.window :=
  checked_step s110 s111 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row8_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move111 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s111.state s111.window = .next s112.state s112.window :=
  checked_step s111 s112 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row16_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move112 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s112.state s112.window = .next s113.state s113.window :=
  checked_step s112 s113 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row5_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move113 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s113.state s113.window = .next s114.state s114.window :=
  checked_step s113 s114 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row8_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move114 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s114.state s114.window = .next s115.state s115.window :=
  checked_step s114 s115 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row16_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move115 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s115.state s115.window = .next s116.state s116.window :=
  checked_step s115 s116 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row5_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move116 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s116.state s116.window = .next s117.state s117.window :=
  checked_step s116 s117 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move117 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s117.state s117.window = .next s118.state s118.window :=
  checked_step s117 s118 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 1 .right row15_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move118 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s118.state s118.window = .next s119.state s119.window :=
  checked_step s118 s119 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move119 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s119.state s119.window = .next s120.state s120.window :=
  checked_step s119 s120 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row8_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move120 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s120.state s120.window = .next s121.state s121.window :=
  checked_step s120 s121 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 2 .right row16_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move121 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s121.state s121.window = .next s122.state s122.window :=
  checked_step s121 s122 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row5_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move122 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s122.state s122.window = .next s123.state s123.window :=
  checked_step s122 s123 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move123 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s123.state s123.window = .next s124.state s124.window :=
  checked_step s123 s124 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 1 .right row15_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move124 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s124.state s124.window = .next s125.state s125.window :=
  checked_step s124 s125 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move125 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s125.state s125.window = .next s126.state s126.window :=
  checked_step s125 s126 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row8_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move126 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s126.state s126.window = .next s127.state s127.window :=
  checked_step s126 s127 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 2 .right row16_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move127 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s127.state s127.window = .next s128.state s128.window :=
  checked_step s127 s128 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row5_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

theorem block096 : LiveTrace normalizingTarget.program 32 s096.state s096.window s128.state s128.window :=
  .more move096 (
  .more move097 (
  .more move098 (
  .more move099 (
  .more move100 (
  .more move101 (
  .more move102 (
  .more move103 (
  .more move104 (
  .more move105 (
  .more move106 (
  .more move107 (
  .more move108 (
  .more move109 (
  .more move110 (
  .more move111 (
  .more move112 (
  .more move113 (
  .more move114 (
  .more move115 (
  .more move116 (
  .more move117 (
  .more move118 (
  .more move119 (
  .more move120 (
  .more move121 (
  .more move122 (
  .more move123 (
  .more move124 (
  .more move125 (
  .more move126 (
  .more move127 (
  .zero _ _))))))))))))))))))))))))))))))))

end Roadmap45.NormalPrefixFirstBlock
