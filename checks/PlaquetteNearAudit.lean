import Mathlib

noncomputable section
namespace TectYM.PlaquetteNearAudit

theorem lower_det (h : ℝ) (hh : 0 ≤ h) :
    (1-1999*h/1000)*(1+3401*h/2000+11*h^2/5) + 29*h/100 ≤
      (1-h/4000)^2 := by
  nlinarith [sq_nonneg h, mul_nonneg hh (sq_nonneg h)]

theorem upper_det (h : ℝ) (hh : 0 ≤ h) (hu : h ≤ 53/100) :
    2*(1+h/4000)^2 + h/5 ≤
      (2-2001*h/1000)*(1+1199*h/1000+11*h^2/5) := by
  have hp : 0 ≤ h*(53/100-h)*(h+1/50) :=
    mul_nonneg (mul_nonneg hh (by linarith)) (by linarith)
  nlinarith [sq_nonneg h, show 0 ≤ (22011/5000:ℝ) * (h*(53/100-h)*(h+1/50)) by
    exact mul_nonneg (by norm_num) hp]

theorem compress (a b u v : ℝ) :
    a^2*u^2+2*a*b*u*v+b^2*v^2 = (a*u+b*v)^2 := by ring

theorem zero_axis (a b c : ℝ) (ha : 0 ≤ a) (hc : 0 ≤ c)
    (h : a*c-b^2 < 0) : b ≠ 0 := by
  intro hb
  rw [hb] at h
  nlinarith [mul_nonneg ha hc]

theorem radial (p q : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    (p+q)^2 - 4*p*q = (p-q)^2 ∧ 0 ≤ p*q := by
  exact ⟨by ring, mul_nonneg hp hq⟩

theorem product (a b d e : ℝ) :
    a*b-d*e = a*(a+b-d-e)-(a-d)*(a-e) := by ring

end TectYM.PlaquetteNearAudit
