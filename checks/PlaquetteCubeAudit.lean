import Mathlib

namespace TectYM.PlaquetteCubeAudit

theorem root_balance (D a b c u v w : ℝ)
    (he : D = a*(u-D)+b*(v-D)+c*(w-D)) :
    (1+a+b+c)*D = a*u+b*v+c*w := by
  linarith

theorem anchor_floor (d q b : ℝ) (hu : b ≤ 1/6)
    (hd : 0 ≤ d) (ho : 2*q/27 ≤ (1+b)*d) :
    4*q/63 ≤ d := by
  nlinarith [mul_le_mul_of_nonneg_right hu hd]

theorem reverse_paths (x y : ℝ) : 2*x*y ≤ x^2+y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem lower_row (h : ℝ) (hh : 0 ≤ h) :
    19*h/100 ≤ 1-h/100000-(1+9*h/5+11*h^2/5)*(1-2*h) := by
  nlinarith [sq_nonneg h, mul_nonneg hh (sq_nonneg h)]

theorem upper_row (h : ℝ) (hh : 0 ≤ h) (hu : h ≤ 53/100) :
    1+2*h/25 ≤ (1+23*h/20+11*h^2/5)*(1-h) := by
  have hp : 0 ≤ h*(53/100-h)*(h+3/50) :=
    mul_nonneg (mul_nonneg hh (by linarith)) (by linarith)
  nlinarith [sq_nonneg h, show 0 ≤ (11/5:ℝ) * (h*(53/100-h)*(h+3/50)) by
    exact mul_nonneg (by norm_num) hp]

theorem double_weights (x y z : ℝ)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z) (uy : y ≤ 1) (uz : z ≤ 1) :
    x*y+y*z+z*x ≤ 1+2*x ∧
    x*y*(2-x-y)+y*z*(2-y-z)+z*x*(2-z-x) ≤ 2-y-z+2*x := by
  have yz : y*z ≤ 1 := by nlinarith [mul_le_mul_of_nonneg_left uz hy]
  have a : y*(2-x-y) ≤ 1 := by nlinarith [sq_nonneg (1-y), mul_nonneg hx hy]
  have b : z*(2-z-x) ≤ 1 := by nlinarith [sq_nonneg (1-z), mul_nonneg hx hz]
  constructor
  · nlinarith [mul_le_mul_of_nonneg_left uy hx, mul_le_mul_of_nonneg_left uz hx]
  · nlinarith [mul_le_mul_of_nonneg_left a hx, mul_le_mul_of_nonneg_left b hx,
      mul_le_mul_of_nonneg_right yz (show 0 ≤ 2-y-z by linarith)]

end TectYM.PlaquetteCubeAudit
