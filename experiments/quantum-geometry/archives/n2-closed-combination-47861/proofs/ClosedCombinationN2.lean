import D5.S3.Quantum.Algebra.AffineWalsh.TypedSKSixStateAcceptance

set_option autoImplicit false

open D5.S0.Rewriting
open TypedSK (Ty Term infer)
open TypedSKCodec (encodeInput)
open TypedSK.Normalization (step?)
open D5.S3.Quantum.Algebra.AffineWalsh
open TypedSKSixStateAcceptance
open D5.S0.Computability.WordNetwork (run)

private def a : Ty := .atom 0
private def b : Ty := .atom 1
private def fTy : Ty := .arr a (.arr a b)
private def endo : Ty := .arr a a
private def outTy : Ty := .arr a b

private def captured : Term :=
  .app (.app (.s fTy endo outTy) (.s a a b))
    (.app (.k endo fTy) (TypedSK.identity a))

private def recordedBits :=
  "1100000000000010001001000000000010000000100011000000000000010100101000000000010000000000010001001011000000000000001000010000000000000000101110100000000011101101101".toList.map (· == '1')

private def request : Request := ⟨[], captured, .arr fTy outTy,
  ⟨1533260, 1034507, captured⟩⟩

private theorem original_frame : encodeInput [] captured = recordedBits := by decide +kernel

set_option maxRecDepth 2048 in
private theorem frame_exact :
    encodeInput request.context request.subject = recordedBits ∧
    recordedBits.length = 163 ∧
    infer request.context request.subject = some request.declared ∧
    step? request.evidence.normal = none := by
  exact ⟨original_frame, rfl, rfl, rfl⟩

private theorem request_round_trip : unpack (pack request) = some request :=
  (request_exact _ _).mpr rfl

private theorem genuine_outer_witness
    (accepted : TypedSKExecutableAcceptance.accept request.context request.subject
      request.declared request.evidence = .ok ()) :
    ∃ n tape, run table n (initial request) = some (.inr (true, tape)) ∧
      CircuitTick.circuitRun n (initial request) = some (.inr (true, tape)) ∧
      observation tape = some (.ok ()) := by
  obtain ⟨n,tape,ht,hc,hr⟩ := run_witness request
  exact ⟨n,tape,ht,hc,hr.trans (congrArg some accepted)⟩

private def frameText (bits : List Bool) : String :=
  String.ofList (bits.map fun bit => if bit then '1' else '0')

#eval do
  let code := pack request
  let some parsed := unpack code | throw (IO.userError "canonical N2 input did not decode")
  unless pack parsed == code && parsed.context.isEmpty &&
      encodeInput parsed.context parsed.subject == recordedBits &&
      parsed.declared == request.declared && parsed.evidence.checkingFuel == 1533260 &&
      parsed.evidence.evaluationFuel == 1034507 &&
      encodeInput parsed.context parsed.evidence.normal == recordedBits do
    throw (IO.userError "the decoded fields differ from the original closed combination")
  let .ok () := TypedSKExecutableAcceptance.accept parsed.context parsed.subject
      parsed.declared parsed.evidence | throw (IO.userError "L3 rejected decoded evidence")
  unless (unpack 0).isNone do
    throw (IO.userError "malformed zero input unexpectedly decoded")
  IO.println s!"pack_nat={code}"
  IO.println s!"pack_bits={code.size} source_bits={recordedBits.length} source={frameText recordedBits}"
  IO.println s!"checking={parsed.evidence.checkingFuel} normalizing={parsed.evidence.evaluationFuel} round_trip=true L3=ok zero=none"

#print axioms frame_exact
#print axioms request_round_trip
#print axioms genuine_outer_witness
