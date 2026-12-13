module
prelude
public import OmegaInit.Core

noncomputable section
@[expose] public section
namespace Omega.ChairColumn

inductive Coarse where
  | l21 | l22 | l77 | l78

inductive Cell where
  | l21 | l22 | l27 | l77 | l78 | l83

def high (b : Bool) (q : Coarse) : Coarse :=
  match q with
  | .l21 | .l78 => Bool.rec .l21 .l22 b
  | .l22 | .l77 => Bool.rec .l78 .l77 b

def low (b : Bool) (q : Coarse) : Cell :=
  match q with
  | .l21 => Bool.rec .l27 .l21 b
  | .l22 => Bool.rec .l22 .l83 b
  | .l77 => Bool.rec .l77 .l83 b
  | .l78 => Bool.rec .l27 .l78 b

def columnLabel (a b c : Bool) (q : Coarse) : Cell := low a (high b (high c q))

def periodEight (a b c : Bool) : Cell :=
  Bool.rec
    (Bool.rec .l27 (Bool.rec .l22 .l77 c) b)
    (Bool.rec (Bool.rec .l21 .l78 c) .l83 b) a

private theorem two_high (b c : Bool) (q : Coarse) :
    Eq (high b (high c q)) (high b (high c Coarse.l21)) :=
  match c, q with
  | .false, .l21 | .false, .l22 | .false, .l77 | .false, .l78 => rfl
  | .true, .l21 | .true, .l22 | .true, .l77 | .true, .l78 => rfl

private theorem base_period (a b c : Bool) :
    Eq (columnLabel a b c Coarse.l21) (periodEight a b c) :=
  match a, b, c with
  | .false, .false, .false | .false, .false, .true | .false, .true, .false | .false, .true, .true => rfl
  | .true, .false, .false | .true, .false, .true | .true, .true, .false | .true, .true, .true => rfl

/-- The three low digits wash out every possible coarser column state. -/
theorem period_eight (a b c : Bool) (q : Coarse) :
    Eq (columnLabel a b c q) (periodEight a b c) :=
  (congrArg (low a) (two_high b c q)).trans (base_period a b c)

def isIdentity (cell : Cell) : Bool :=
  match cell with
  | .l21 => .true
  | .l22 | .l27 | .l77 | .l78 | .l83 => .false

private theorem period_identity (a b c : Bool) :
    Eq (isIdentity (periodEight a b c)) (a.and (b.not.and c.not)) :=
  match a, b, c with
  | .false, .false, .false | .false, .false, .true | .false, .true, .false | .false, .true, .true => rfl
  | .true, .false, .false | .true, .false, .true | .true, .true, .false | .true, .true, .true => rfl

/-- Label 21 reads precisely the three-bit residue 1, least significant bit first. -/
theorem label_identity (a b c : Bool) (q : Coarse) :
    Eq (isIdentity (columnLabel a b c q)) (a.and (b.not.and c.not)) :=
  (congrArg isIdentity (period_eight a b c q)).trans (period_identity a b c)

end Omega.ChairColumn
