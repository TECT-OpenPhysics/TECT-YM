import Mathlib

noncomputable section
namespace TectYM.PlaquetteNearSeam

theorem rate_identity (o r a b : ℝ) :
    o*r-a*b = o*(o+r-a-b)-(o-a)*(o-b) := by ring

theorem lower_slack (h : ℝ) (hh : 0 ≤ h) :
    3*h/10 ≤ 1-(1+17*h/10+2*h^2)*(1-2*h) := by
  nlinarith [mul_nonneg hh (sq_nonneg h)]

theorem upper_slack (h : ℝ) (hh : 0 ≤ h) (hu : h ≤ 13/25) :
    h/20 ≤ (1+23*h/20+2*h^2)*(1-h)-1 := by
  have h₁ : 0 ≤ h*(13/25-h)*(2*h+19/100) :=
    mul_nonneg (mul_nonneg hh (by linarith)) (by linarith)
  nlinarith

theorem product_increment (o c a p q h l m : ℝ) :
    o*(c+4*l*(m+7*h/20)*(p+q)) -
      (a+4*l*m*p)*(a+4*l*m*q) =
    o*c-a^2 + 4*l*(o*(7*h/20)+(o-a)*m)*(p+q)
      - 16*l^2*m^2*p*q := by ring

theorem radial (p q : ℝ) : 4*p*q ≤ (p+q)^2 := by
  nlinarith [sq_nonneg (p-q)]

theorem cone_budget (r : ℝ) (hr : 0 ≤ r) (hs : r ≤ 1/100) :
    91*r/100 ≤ 95*r/100 - 3*r^2 := by
  nlinarith [mul_nonneg hr (sub_nonneg.mpr hs)]

end TectYM.PlaquetteNearSeam
