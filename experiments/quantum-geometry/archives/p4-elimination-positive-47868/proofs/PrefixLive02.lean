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

private theorem move064 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s064.state s064.window = .next s065.state s065.window :=
  checked_step s064 s065 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row5_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move065 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s065.state s065.window = .next s066.state s066.window :=
  checked_step s065 s066 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row8_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move066 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s066.state s066.window = .next s067.state s067.window :=
  checked_step s066 s067 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row16_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move067 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s067.state s067.window = .next s068.state s068.window :=
  checked_step s067 s068 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row5_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move068 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s068.state s068.window = .next s069.state s069.window :=
  checked_step s068 s069 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row8_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move069 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s069.state s069.window = .next s070.state s070.window :=
  checked_step s069 s070 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row16_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move070 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s070.state s070.window = .next s071.state s071.window :=
  checked_step s070 s071 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row5_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move071 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s071.state s071.window = .next s072.state s072.window :=
  checked_step s071 s072 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .left row8_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move072 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s072.state s072.window = .next s073.state s073.window :=
  checked_step s072 s073 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row16_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move073 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s073.state s073.window = .next s074.state s074.window :=
  checked_step s073 s074 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 2 .right row5_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move074 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s074.state s074.window = .next s075.state s075.window :=
  checked_step s074 s075 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move075 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s075.state s075.window = .next s076.state s076.window :=
  checked_step s075 s076 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 2 1 .right row15_2
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move076 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s076.state s076.window = .next s077.state s077.window :=
  checked_step s076 s077 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move077 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s077.state s077.window = .next s078.state s078.window :=
  checked_step s077 s078 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move078 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s078.state s078.window = .next s079.state s079.window :=
  checked_step s078 s079 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move079 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s079.state s079.window = .next s080.state s080.window :=
  checked_step s079 s080 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move080 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s080.state s080.window = .next s081.state s081.window :=
  checked_step s080 s081 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move081 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s081.state s081.window = .next s082.state s082.window :=
  checked_step s081 s082 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move082 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s082.state s082.window = .next s083.state s083.window :=
  checked_step s082 s083 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move083 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s083.state s083.window = .next s084.state s084.window :=
  checked_step s083 s084 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move084 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s084.state s084.window = .next s085.state s085.window :=
  checked_step s084 s085 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move085 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s085.state s085.window = .next s086.state s086.window :=
  checked_step s085 s086 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move086 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s086.state s086.window = .next s087.state s087.window :=
  checked_step s086 s087 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move087 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s087.state s087.window = .next s088.state s088.window :=
  checked_step s087 s088 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move088 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s088.state s088.window = .next s089.state s089.window :=
  checked_step s088 s089 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move089 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s089.state s089.window = .next s090.state s090.window :=
  checked_step s089 s090 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move090 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s090.state s090.window = .next s091.state s091.window :=
  checked_step s090 s091 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move091 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s091.state s091.window = .next s092.state s092.window :=
  checked_step s091 s092 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move092 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s092.state s092.window = .next s093.state s093.window :=
  checked_step s092 s093 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move093 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s093.state s093.window = .next s094.state s094.window :=
  checked_step s093 s094 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row15_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move094 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s094.state s094.window = .next s095.state s095.window :=
  checked_step s094 s095 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .right row5_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

private theorem move095 : RandomAccessTape.IndexedProgram.tick normalizingTarget.program s095.state s095.window = .next s096.state s096.window :=
  checked_step s095 s096 (by unfold Snapshot.Valid; decide +kernel)
    (by unfold Snapshot.Valid; decide +kernel) 1 1 .left row8_1
    (by rfl) (by decide +kernel) (fun _ => by decide +kernel) (by rfl) (by rfl)

theorem block064 : LiveTrace normalizingTarget.program 32 s064.state s064.window s096.state s096.window :=
  .more move064 (
  .more move065 (
  .more move066 (
  .more move067 (
  .more move068 (
  .more move069 (
  .more move070 (
  .more move071 (
  .more move072 (
  .more move073 (
  .more move074 (
  .more move075 (
  .more move076 (
  .more move077 (
  .more move078 (
  .more move079 (
  .more move080 (
  .more move081 (
  .more move082 (
  .more move083 (
  .more move084 (
  .more move085 (
  .more move086 (
  .more move087 (
  .more move088 (
  .more move089 (
  .more move090 (
  .more move091 (
  .more move092 (
  .more move093 (
  .more move094 (
  .more move095 (
  .zero _ _))))))))))))))))))))))))))))))))

end Roadmap45.NormalPrefixFirstBlock
