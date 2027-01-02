import CompactTick
import D5.S0.Rewriting.TypedSKProofEvidence
import Batteries.Tactic.OpenPrivate

set_option autoImplicit false
namespace D5.S0.Rewriting.P4Radix
open D5.S0.Computability.WordNetwork (Word)
open Nat.Partrec (Code)
open TypedSK (Ty Term identity)
open TypedSKCodec (Bits encodeInput)
open P4CompactReplay (content side push popHead popTail)
open private doubling quotient timesRadix head peel from CompactTape
open private Scalar Scalar.code Scalar.value Scalar.correct fst snd lit arg inc comp pair
  pred add add_value sub sub_value repeatStep from D5.S0.Rewriting.TypedSKRunCode

def hyp : Bits := encodeInput [.atom 0] (.var 0)
def closed : Bits := encodeInput [] (identity (.atom 0))
def words (bs : Bits) : List Word := bs.map (fun b => if b then 2 else 1)
def code4 : List Word → Nat
  | [] => 0
  | a :: xs => a.val + 4 * code4 xs

def side4 (ws : List Word) : Nat := Nat.pair ws.length (code4 ws)
def budget := 2^4096
def sample (tag : String) (ws : List Word) : IO Unit := do
  let x := content ws
  let q := x / 4096
  let m := x.sqrt
  IO.println s!"{tag} wordlength={ws.length} content4096={x} size={x.size} sideBits={(side ws).size} content4={code4 ws} size4={(code4 ws).size} side4Bits={(side4 ws).size}"
  IO.println s!"first word={(ws.headD 0).val} tail={q} half-shell={m} half-main-inc={m*(m/2)} push-inc={4095*x} head-sub={4096*q}"
  unless q == content ws.tail && x % 4096 == (ws.headD 0).val do throw (IO.userError "wrong radix")
  unless (side ws).size < 4096 && (side4 ws).size < 4096 do throw (IO.userError "out of range")

#eval sample "blank" [0]
#eval sample "pair" [1,1]
#eval sample "triple" [1,1,1]
#eval sample "hyp" (words hyp)
#eval sample "I" (words closed)

#eval words hyp |>.map Fin.val
#eval words closed |>.map Fin.val
#eval [1,2,3,4,5,6].map (fun n => ((List.replicate n (1 : Word)).length,content (List.replicate n 1)))
end D5.S0.Rewriting.P4Radix
