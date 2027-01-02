import FirstContinuation
import Block512To1536
import Block1536To5632
import Block5632To9728
import Block9728To13824
import Block13824To17920
import Block17920To22016
import Block22016To26112
import Block26112To30208
import Block30208To34304
import Block34304To38400
import Block38400To42496
import Block42496To46592
import Block46592To50688
import Block50688To54784
import Block54784To58880
import Block58880To62976
import Block62976To67072
import Block67072To71168
import Block71168To75264
import Block75264To79360
import Block79360To83456
import Block83456To87552
import Block87552To91648
import Block91648To95744
import Block95744To99840
import Block99840To103488

set_option autoImplicit false
set_option maxRecDepth 8192

namespace Roadmap45.NormalFullContinuation

open D5.S0.Rewriting.TypedSKExecutableAcceptance (normalizingTarget)
open Roadmap45.IndexedWindow.L2 (LiveTrace fixture initialWindow)
open Roadmap45.NormalPathWitness (live_append tailState0 tailWindow0)
open Roadmap45.NormalPrefixFirstBlock (s256 first256)

private theorem seam512 : at512 = from512 := rfl
private theorem path512To1536 : LiveTrace normalizingTarget.program 1024
    at512.source.state at512.source.window until1536.source.state until1536.source.window := by
  rw [seam512]
  exact block512To1536

private theorem seam1536 : until1536 = from1536 := rfl
private theorem path1536To5632 : LiveTrace normalizingTarget.program 4096
    until1536.source.state until1536.source.window until5632.source.state until5632.source.window := by
  rw [seam1536]
  exact block1536To5632

private theorem seam5632 : until5632 = from5632 := rfl
private theorem path5632To9728 : LiveTrace normalizingTarget.program 4096
    until5632.source.state until5632.source.window until9728.source.state until9728.source.window := by
  rw [seam5632]
  exact block5632To9728

private theorem seam9728 : until9728 = from9728 := rfl
private theorem path9728To13824 : LiveTrace normalizingTarget.program 4096
    until9728.source.state until9728.source.window until13824.source.state until13824.source.window := by
  rw [seam9728]
  exact block9728To13824

private theorem seam13824 : until13824 = from13824 := rfl
private theorem path13824To17920 : LiveTrace normalizingTarget.program 4096
    until13824.source.state until13824.source.window until17920.source.state until17920.source.window := by
  rw [seam13824]
  exact block13824To17920

private theorem seam17920 : until17920 = from17920 := rfl
private theorem path17920To22016 : LiveTrace normalizingTarget.program 4096
    until17920.source.state until17920.source.window until22016.source.state until22016.source.window := by
  rw [seam17920]
  exact block17920To22016

private theorem seam22016 : until22016 = from22016 := rfl
private theorem path22016To26112 : LiveTrace normalizingTarget.program 4096
    until22016.source.state until22016.source.window until26112.source.state until26112.source.window := by
  rw [seam22016]
  exact block22016To26112

private theorem seam26112 : until26112 = from26112 := rfl
private theorem path26112To30208 : LiveTrace normalizingTarget.program 4096
    until26112.source.state until26112.source.window until30208.source.state until30208.source.window := by
  rw [seam26112]
  exact block26112To30208

private theorem seam30208 : until30208 = from30208 := rfl
private theorem path30208To34304 : LiveTrace normalizingTarget.program 4096
    until30208.source.state until30208.source.window until34304.source.state until34304.source.window := by
  rw [seam30208]
  exact block30208To34304

private theorem seam34304 : until34304 = from34304 := rfl
private theorem path34304To38400 : LiveTrace normalizingTarget.program 4096
    until34304.source.state until34304.source.window until38400.source.state until38400.source.window := by
  rw [seam34304]
  exact block34304To38400

private theorem seam38400 : until38400 = from38400 := rfl
private theorem path38400To42496 : LiveTrace normalizingTarget.program 4096
    until38400.source.state until38400.source.window until42496.source.state until42496.source.window := by
  rw [seam38400]
  exact block38400To42496

private theorem seam42496 : until42496 = from42496 := rfl
private theorem path42496To46592 : LiveTrace normalizingTarget.program 4096
    until42496.source.state until42496.source.window until46592.source.state until46592.source.window := by
  rw [seam42496]
  exact block42496To46592

private theorem seam46592 : until46592 = from46592 := rfl
private theorem path46592To50688 : LiveTrace normalizingTarget.program 4096
    until46592.source.state until46592.source.window until50688.source.state until50688.source.window := by
  rw [seam46592]
  exact block46592To50688

private theorem seam50688 : until50688 = from50688 := rfl
private theorem path50688To54784 : LiveTrace normalizingTarget.program 4096
    until50688.source.state until50688.source.window until54784.source.state until54784.source.window := by
  rw [seam50688]
  exact block50688To54784

private theorem seam54784 : until54784 = from54784 := rfl
private theorem path54784To58880 : LiveTrace normalizingTarget.program 4096
    until54784.source.state until54784.source.window until58880.source.state until58880.source.window := by
  rw [seam54784]
  exact block54784To58880

private theorem seam58880 : until58880 = from58880 := rfl
private theorem path58880To62976 : LiveTrace normalizingTarget.program 4096
    until58880.source.state until58880.source.window until62976.source.state until62976.source.window := by
  rw [seam58880]
  exact block58880To62976

private theorem seam62976 : until62976 = from62976 := rfl
private theorem path62976To67072 : LiveTrace normalizingTarget.program 4096
    until62976.source.state until62976.source.window until67072.source.state until67072.source.window := by
  rw [seam62976]
  exact block62976To67072

private theorem seam67072 : until67072 = from67072 := rfl
private theorem path67072To71168 : LiveTrace normalizingTarget.program 4096
    until67072.source.state until67072.source.window until71168.source.state until71168.source.window := by
  rw [seam67072]
  exact block67072To71168

private theorem seam71168 : until71168 = from71168 := rfl
private theorem path71168To75264 : LiveTrace normalizingTarget.program 4096
    until71168.source.state until71168.source.window until75264.source.state until75264.source.window := by
  rw [seam71168]
  exact block71168To75264

private theorem seam75264 : until75264 = from75264 := rfl
private theorem path75264To79360 : LiveTrace normalizingTarget.program 4096
    until75264.source.state until75264.source.window until79360.source.state until79360.source.window := by
  rw [seam75264]
  exact block75264To79360

private theorem seam79360 : until79360 = from79360 := rfl
private theorem path79360To83456 : LiveTrace normalizingTarget.program 4096
    until79360.source.state until79360.source.window until83456.source.state until83456.source.window := by
  rw [seam79360]
  exact block79360To83456

private theorem seam83456 : until83456 = from83456 := rfl
private theorem path83456To87552 : LiveTrace normalizingTarget.program 4096
    until83456.source.state until83456.source.window until87552.source.state until87552.source.window := by
  rw [seam83456]
  exact block83456To87552

private theorem seam87552 : until87552 = from87552 := rfl
private theorem path87552To91648 : LiveTrace normalizingTarget.program 4096
    until87552.source.state until87552.source.window until91648.source.state until91648.source.window := by
  rw [seam87552]
  exact block87552To91648

private theorem seam91648 : until91648 = from91648 := rfl
private theorem path91648To95744 : LiveTrace normalizingTarget.program 4096
    until91648.source.state until91648.source.window until95744.source.state until95744.source.window := by
  rw [seam91648]
  exact block91648To95744

private theorem seam95744 : until95744 = from95744 := rfl
private theorem path95744To99840 : LiveTrace normalizingTarget.program 4096
    until95744.source.state until95744.source.window until99840.source.state until99840.source.window := by
  rw [seam95744]
  exact block95744To99840

private theorem seam99840 : until99840 = from99840 := rfl
private theorem path99840To103488 : LiveTrace normalizingTarget.program 3648
    until99840.source.state until99840.source.window until103488.source.state until103488.source.window := by
  rw [seam99840]
  exact block99840To103488

theorem continuationTo103488 : LiveTrace normalizingTarget.program 103232 s256.state s256.window
    until103488.source.state until103488.source.window :=
  (live_append (live_append (live_append (live_append (live_append continuation256To512 path512To1536) (live_append path1536To5632 path5632To9728)) (live_append (live_append path9728To13824 path13824To17920) path17920To22016)) (live_append (live_append (live_append path22016To26112 path26112To30208) (live_append path30208To34304 path34304To38400)) (live_append (live_append path38400To42496 path42496To46592) path46592To50688))) (live_append (live_append (live_append (live_append path50688To54784 path54784To58880) (live_append path58880To62976 path62976To67072)) (live_append (live_append path67072To71168 path71168To75264) path75264To79360)) (live_append (live_append (live_append path79360To83456 path83456To87552) path87552To91648) (live_append (live_append path91648To95744 path95744To99840) path99840To103488))))

#print axioms continuationTo103488
theorem late_anchor_state : until103488.source.state = tailState0 := rfl
theorem late_anchor_window : until103488.source.window = tailWindow0 := rfl

theorem full_continuation : LiveTrace normalizingTarget.program 103232
    s256.state s256.window tailState0 tailWindow0 := by
  rw [← late_anchor_state, ← late_anchor_window]
  exact continuationTo103488

theorem actualPrefix103488 :
    LiveTrace normalizingTarget.program 103488 (normalizingTarget.initial fixture).state
      (initialWindow fixture) tailState0 tailWindow0 :=
  live_append first256 full_continuation

#print axioms full_continuation
#print axioms actualPrefix103488
end Roadmap45.NormalFullContinuation
