import Mathlib

noncomputable section
namespace TectYM.FluctuationAudit

/- Scalar checks only. The path comparisons, integrals and limiting
operators are established separately in the analytic argument. -/

theorem replacement (s old new : ℝ) (h : s ≤ s - old + new) :
    old ≤ new := by linarith

theorem colors (d v A r : ℝ) (ha : 0 < A) (hd : d^2/2 ≤ A)
    (hv : 0 ≤ v) (hr : r ≤ 3*A) (hs : A^2 ≤ v*r) :
    d^2/6 ≤ v := by
  have h : A ≤ 3*v := by
    apply le_of_mul_le_mul_right _ ha
    nlinarith only [hs, mul_le_mul_of_nonneg_left hr hv]
  linarith

theorem signed_rates (x y t : ℝ) :
    (t/2*(1+x)*(1+y) - t/2*(1-x)*(1-y) = t*(x+y)) ∧
    (t/2*(1+x)*(1+y) + t/2*(1-x)*(1-y) - t = t*x*y) := by
  constructor <;> ring

theorem subset_loss (u : ℝ) (hu : 0 ≤ u) :
    2*((1+5*u)^4 - 1) ≤ 5*(1+4*u)^4 := by
  have h : 0 ≤ 5 + 40*u + 180*u^2 + 280*u^3 + 30*u^4 := by positivity
  linarith only [h]

theorem quotient_shift (e b z : ℝ) (hz : z = 0) (he : 0 ≤ e)
    (h : e ≤ b^2*z) : e = 0 := by
  subst z
  simp only [mul_zero] at h
  exact le_antisymm h he

theorem affine_minorant (x h r : ℝ) (hr : h < r) (hx : x ≤ r) :
    (x-h)/(r-h) ≤ (if h ≤ x then (1 : ℝ) else 0) := by
  apply (div_le_iff₀ (sub_pos.mpr hr)).mpr
  split <;> linarith

end TectYM.FluctuationAudit
