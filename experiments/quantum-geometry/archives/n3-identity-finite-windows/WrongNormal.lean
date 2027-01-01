import MismatchRequest
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false

namespace R5.BadIdentityNormal
open D5.S0.Computability.WordNetwork
open D5.S0.Rewriting.TypedSKValueCodec (packInput unpackInput)
open D5.S0.Rewriting.TypedSKCodec (Bits)
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance
  (Request initial table pack unpack)
open D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateEquivalence (firstBudget first_budget_spec)
open ClosedAtomBoundary (controlRequest)
open R5.ShortIdentity (inputWord typeFrame normalFrame)
open private start_split window pad safeAdvance verified8192 checked_take
  safe_for_all_suffixes prefix_fuel_exhausted from PrefixTransfer

def originalLeftTail := (initial wrongRequest).tape.left.drop 513
def originalRightTail := (initial wrongRequest).tape.right.drop 513

private theorem drop_tail (near far : List Word) (width : near.length = 513) :
    (near ++ far).drop 513 = far := by
  rw [← width]
  exact List.drop_append_length (l₁ := near) (l₂ := far)

private theorem exact_window_start :
    initial wrongRequest = pad (window 513) originalLeftTail originalRightTail := by
  obtain ⟨l, r, start⟩ := start_split wrongRequest
  have left := congrArg (fun c : Config => c.tape.left) start
  have right := congrArg (fun c : Config => c.tape.right) start
  change (initial wrongRequest).tape.left = (window 513).tape.left ++ l at left
  change (initial wrongRequest).tape.right = (window 513).tape.right ++ r at right
  have wl : (window 513).tape.left.length = 513 := by decide +kernel
  have wr : (window 513).tape.right.length = 513 := by decide +kernel
  have hl := drop_tail (window 513).tape.left l wl
  have hr := drop_tail (window 513).tape.right r wr
  have lt : originalLeftTail = l := (congrArg (List.drop 513) left).trans hl
  have rt : originalRightTail = r := (congrArg (List.drop 513) right).trans hr
  rw [lt, rt]
  exact start

theorem prefix_with_original_tails :
    ∃ out, safeAdvance table 512 (window 513) = some out ∧
      Advances table 512 (initial wrongRequest) (pad out originalLeftTail originalRightTail) := by
  have valid := verified8192
  have canRun : ∃ out, safeAdvance table 512 (window 513) = some out := by
    cases whole : safeAdvance table 8192 (window 513) with
    | none => rw [whole] at valid; cases valid
    | some out => exact checked_take whole 512 (by decide)
  obtain ⟨out, ran⟩ := canRun
  refine ⟨out, ran, ?_⟩
  rw [exact_window_start]
  exact safe_for_all_suffixes table 512 _ _ ran originalLeftTail originalRightTail

theorem no_result_in_window (k : Nat) (h : k ≤ 512) :
    run table k (initial wrongRequest) = none := by
  obtain ⟨_, _, steps⟩ := prefix_with_original_tails
  exact prefix_fuel_exhausted steps k h

theorem first_budget_gt_512 : 512 < firstBudget wrongRequest := by
  obtain ⟨_, halt, _, _⟩ := (first_budget_spec wrongRequest).2
  by_contra! early
  rw [no_result_in_window _ early] at halt
  exact Option.some_ne_none _ halt.symm

private def render (w : Bits) : String :=
  String.ofList (w.map fun b => if b then '1' else '0')

private def bindRaw : IO Unit := do
  let raw := pack wrongRequest
  let some req := unpack raw | throw (IO.userError "exact original N2 request did not unpack")
  let w := inputWord req
  let c := req.evidence.checkingFuel
  let e := req.evidence.evaluationFuel
  let evalInput := packInput (w,e)
  unless pack req == raw && raw != pack controlRequest &&
      req.context.isEmpty && w == inputWord controlRequest &&
      typeFrame req == typeFrame controlRequest &&
      normalFrame req == [true,true,false,false,true,false,false] &&
      c == 222529 && e == 155971 && w.length == 60 do
    throw (IO.userError "original N2 request fields changed")
  unless unpackInput raw.unpair.1 == some (w,c) && unpackInput evalInput == some (w,e) do
    throw (IO.userError "original source slots did not round-trip")
  IO.FS.writeFile "wrong-normal.nat" s!"{raw}\n"
  IO.FS.writeFile "source.bits" (render w ++ "\n")
  IO.FS.writeFile "declared-type.bits" (render (typeFrame req) ++ "\n")
  IO.FS.writeFile "claimed-normal.bits" (render (normalFrame req) ++ "\n")
  IO.println s!"raw={raw} raw-bits={raw.size} check-fuel={c} eval-fuel={e} context={req.context.length}"
  IO.println s!"checking-slot={raw.unpair.1} evaluation-slot={evalInput}"
  IO.println s!"source={render w} declared-type={render (typeFrame req)} claimed-normal={render (normalFrame req)}"

private def offset (c : Config) : Int := 513 - (c.tape.right.length : Int)

private def emitBoundary (f : IO.FS.Handle) (i : Nat) (c : Config) : IO Unit := do
  let digits (side : List Word) := String.ofList (side.map fun x => Char.ofNat (48+x.val))
  f.putStr s!"{i}\t{offset c}\t{c.state.val}\t{digits c.tape.left}\t{digits c.tape.right}\n"

private def physical (out rows : IO.FS.Handle) (i : Nat) (c : Config) : Nat → IO Config
  | 0 => do
    emitBoundary out i c
    return c
  | n+1 => do
    if c.tape.left.isEmpty || c.tape.right.isEmpty then
      throw (IO.userError s!"step {i} would touch an unknown suffix")
    emitBoundary out i c
    match tick table c with
    | .next next =>
      rows.putStr s!"row {i} offset={offset c} q={c.state.val} scan={c.tape.scan.val} next={next.state.val}\n"
      physical out rows (i+1) next n
    | _ => throw (IO.userError s!"early halt or fault at {i}")

def exportWindow : IO Unit := do
  bindRaw
  let out ← IO.FS.Handle.mk "window-512.tsv" .write
  let rows ← IO.FS.Handle.mk "rows-512.tsv" .write
  let start ← IO.monoNanosNow
  let c ← physical out rows 0 (window 513) 512
  out.flush
  rows.flush
  IO.println s!"physical-runs=1 ticks=512 offset={offset c} state={c.state.val} next-scan={c.tape.scan.val} left={c.tape.left.length} right={c.tape.right.length} export_ns={(← IO.monoNanosNow)-start}"

#print axioms prefix_with_original_tails
#print axioms no_result_in_window
#print axioms first_budget_gt_512
end R5.BadIdentityNormal
