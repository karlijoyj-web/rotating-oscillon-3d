-- SPDX-License-Identifier: MIT
import Std

/-! Algebra for the undamped radial linear perturbation. Each pair holds the
real and imaginary components of w = r ψ. The C stencil has weights
(-1, 16, -30, 16, -1)/(12 h²). The statements use its numerator. -/
namespace IsolatedSpin

variable {K : Type} [Lean.Grind.CommRing K]

def wedge (a b : K × K) : K := a.1 * b.2 - a.2 * b.1

/-- Twelve times grid spacing times the outward current at the cut b | c. -/
def face (a b c d : K × K) : K :=
  16 * wedge b c - wedge a c - wedge b d

def stencil (a b c d e : K) : K := -a + 16*b - 30*c + 16*d - e

/-- For angular momentum density -wedge(w,w_t), the real potential cancels.
The left side is 12 h² times its time derivative after substituting the
semidiscrete equation. The parameter v includes 12 h² and the centrifugal term. -/
theorem cell_balance (a b c d e : K × K) (v : K) :
    c.2 * (stencil a.1 b.1 c.1 d.1 e.1 - v*c.1) -
    c.1 * (stencil a.2 b.2 c.2 d.2 e.2 - v*c.2) =
    face a b c d - face b c d e := by
  unfold face wedge stencil
  grind

def accumulate (f : Nat → K) : Nat → K
  | 0 => 0
  | n + 1 => accumulate f n + f n

/-- Summing over any interval leaves its two boundary currents. -/
theorem interval_balance (change flux : Nat → K)
    (localLaw : ∀ i, change i = flux i - flux (i+1)) (n : Nat) :
    accumulate change n = flux 0 - flux n := by
  induction n with
  | zero => simp [accumulate]; grind
  | succ n ih =>
    simp only [accumulate, ih, localLaw]
    grind

/-- Scaling a perturbation and its velocity by the same real factor gives
quadratic scaling of the linear-mode angular momentum. -/
theorem seed_scaling (k : K) (w velocity : K × K) :
    -wedge (k*w.1, k*w.2) (k*velocity.1, k*velocity.2) =
    k*k*(-wedge w velocity) := by
  unfold wedge
  grind

end IsolatedSpin
