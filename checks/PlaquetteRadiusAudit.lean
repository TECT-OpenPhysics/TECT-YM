import Mathlib

namespace TectYM.PlaquetteRadiusAudit

theorem disk_price (x y : ℝ) :
    2*(x^2+y^2)-(x+y)^2 = (x-y)^2 := by
  ring

theorem plane_test (q : ℝ) (lo : 49/100 ≤ q) (hi : q ≤ 17/10) :
    1/100 ≤ ((q+2-1/10)/2-1)*((q+2-1/10)/2-q-(1-q/2)/16)-1/16 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr lo) (sub_nonneg.mpr hi)]

theorem pole_price (q A : ℝ) (h : A*(q-1) = q) :
    A-q = A*(2-q) := by
  linarith

theorem direct_saving (d u : ℝ) (hd : 0 ≤ d) (hu : 0 ≤ u) :
    34/100*d ≤ d/2 + (7/5-1/8)*u -
      (17/7)*(d/16 + (3/40+3/8)*u) := by
  linarith

theorem feedback (H A B P V : ℝ) :
    256*((H+A^2/2-A*B)*P+2*(V-H)) =
      256*(H+A^2/2)*P - 256*A*B*P + 512*(V-H) := by
  ring

theorem absolute_loss (v : ℝ) (lo : 0 ≤ v) (hi : v ≤ 1/9) :
    1 < 4*(34/100)*(2+18*v)-81*(421/100)*v^2-1/1000 := by
  nlinarith [mul_nonneg lo (sub_nonneg.mpr hi)]

end TectYM.PlaquetteRadiusAudit
