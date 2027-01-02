import StreamWindow
import StreamJoin

set_option autoImplicit false
namespace D5.S0.Rewriting.P4StreamingBody

open Nat.Partrec (Code)
open TypedSK (Ty)
open TypedSKCodec (Bits)
open Lax51Proofs.RamToTM (bitsValue)
open P4NegativeConeCode (pack packed_length cone_plan_value)
open P4NegativeRowsCode (flip_value)
open P4StreamRows (streamEdges streamAtoms reverseStack reverse_value edgeStream atomStream
  edge_stream atom_stream)
open P4StreamWindow (buffer fieldLimit appendField append_field)
open private Scalar Scalar.code Scalar.value Scalar.correct arg lit inc fst snd comp pair
  dispatch dispatch_value from D5.S0.Rewriting.TypedSKRunCode
open private lessFlag lessFlag_value from PairBoundaryCode
open private modelInputs width marks rootField from NegativeModelEndpoint
open private putNat putRows body from D5.S0.Rewriting.TypedSKNegativeProofWire
open private put_nat_append natBlock from NegativeCanonicalWire

private def plan : Scalar := comp
  (pair (pair (comp fst fst) (comp reverseStack (comp snd fst))) (comp reverseStack snd))
  modelInputs

-- Environment is (((formula-width,old marks),ascending AST plan),ascending worlds).
private def edgeArgs : Scalar := pair (comp fst (comp fst fst)) (pair snd (lit 0))
private def atomArgs : Scalar := pair fst (pair snd (lit 0))
private def count : Scalar := comp inc snd
private def edgeCount : Scalar := comp (streamEdges count) edgeArgs
private def atomCount : Scalar := comp (streamAtoms count) atomArgs

private def emit : Scalar :=
  comp appendField (pair (comp snd fst) (comp appendField (pair (comp fst fst) snd)))
private def initial : Scalar := pair snd (pair (lit 0) (lit 0))
private def emitSize : Scalar := comp appendField (pair (comp fst (comp snd fst)) initial)
private def emitRoot : Scalar := comp appendField (pair (lit 0) emitSize)
private def emitEdgeCount : Scalar := comp appendField (pair (comp edgeCount fst) emitRoot)
private def emitEdges : Scalar := comp (streamEdges emit)
  (pair (comp fst (comp fst (comp fst fst))) (pair (comp snd fst) emitEdgeCount))
private def emitAtomCount : Scalar := comp appendField (pair (comp atomCount fst) emitEdges)
private def emitAtoms : Scalar := comp (streamAtoms emit)
  (pair (comp fst fst) (pair (comp snd fst) emitAtomCount))

/-- Input is (original table/observation packet, bit offset). The result is
(offset,(full canonical delimiter length, selected 16-bit window)).
Only the cone and AST plans are stored. The two counts are separate folds. -/
def window : Scalar := comp emitAtoms (pair (comp plan fst) snd)

def atOffset (o : Nat) : Scalar := comp window (pair arg (lit o))
def windowCode (o : Nat) : Code := P4NegativeIngress.endpoint (atOffset o)

-- Canonical join for a body of at most two windows. Larger bodies are
-- still available to windowCode, with their original length in every window.
private def limb : Scalar := comp snd snd
private def len : Scalar := comp fst snd
private def both : Scalar := pair (atOffset 0) (atOffset 16)
private def join : Scalar := comp P4StreamJoin.joinChunks (pair (comp limb fst) (comp limb snd))
private def noMoreThan32 : Scalar := comp lessFlag (pair (comp len fst) (lit 33))
private def compact : Scalar := dispatch noMoreThan32 (lit 0) (pair (comp len fst) join)

def wire : Code := P4NegativeIngress.endpoint (comp compact both)

theorem malformed (raw : Nat) (bad : TypedSKGoalCodec.decode raw = none) :
    wire.eval raw = Part.some 0 := P4NegativeIngress.rejected _ raw bad

private theorem emit_value (o a b : Nat) (bits : Bits)
    (af : a.bits.length ≤ fieldLimit) (bf : b.bits.length ≤ fieldLimit) :
    Scalar.value emit (Nat.pair (Nat.pair a b) (buffer o bits)) =
      buffer o (bits ++ putNat a (putNat b [])) := by
  simp only [emit, comp, pair, fst, snd, Nat.unpair_pair, append_field _ _ _ af, append_field _ _ _ bf]
  rw [put_nat_append a (putNat b [])]
  exact congrArg (buffer o) (List.append_assoc bits (putNat a []) (putNat b []))

-- A relation fold writes or counts the same ordered enumeration.
private def rowsEmit (i j : Nat) (rows : List (Nat × Nat)) : List (Nat × Nat) := rows ++ [(i,j)]

def edgeRows (ws : List Nat) : List (Nat × Nat) := edgeStream rowsEmit ws []
def atomRows (m bits : Nat) (asts ws : List Nat) : List (Nat × Nat) := atomStream rowsEmit m bits asts ws []

def listedBody (m bits : Nat) (asts ws : List Nat) : Bits :=
  let es := edgeRows ws
  let as := atomRows m bits asts ws
  putNat ws.length (putNat 0 (putNat es.length (putRows es (putNat as.length (putRows as [])))))

#print axioms malformed
#print axioms emit_value
end D5.S0.Rewriting.P4StreamingBody
