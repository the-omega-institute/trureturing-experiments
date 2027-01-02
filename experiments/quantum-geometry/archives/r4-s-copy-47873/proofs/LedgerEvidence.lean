import LedgerRows
import LedgerPoints

set_option autoImplicit false

namespace Roadmap45.SCopyMovement

instance : DecidableEq StackConfig := fun ⟨q,r⟩ ⟨u,s⟩ =>
  if h : q = u ∧ r = s then isTrue (by rw [h.1,h.2])
  else isFalse (fun e => h (by cases e; exact ⟨rfl,rfl⟩))

instance : DecidableEq Point := fun ⟨c,p,n⟩ ⟨d,q,m⟩ =>
  if h : c = d ∧ p = q ∧ n = m then isTrue (by rw [h.1,h.2.1,h.2.2])
  else isFalse (fun e => h (by cases e; exact ⟨rfl,rfl,rfl⟩))

def batch : List Nat → Point → Option Point
  | [], p => some p
  | size::rest, p =>
    match block rows size p with
    | some mid => batch rest mid
    | none => none

theorem batch_certified (push : PushRule) (sizes : List Nat) (p q : Point)
    (result : batch sizes p = some q) : Certified p q := by
  induction sizes generalizing p q with
  | nil =>
    cases Option.some.inj result
    simp [Certified]
  | cons size rest ih =>
    unfold batch at result
    cases h : block rows size p with
    | none => simp only [h, reduceCtorEq] at result
    | some mid =>
      have tail : batch rest mid = some q := by simpa only [h] using result
      exact (block_certified push rows rows_exact size p mid h).join (ih mid q tail)

end Roadmap45.SCopyMovement
