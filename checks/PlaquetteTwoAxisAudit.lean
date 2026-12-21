import Mathlib

noncomputable section
namespace TectYM.PlaquetteTwoAxisAudit

/- Scalar parts of the spectral and error comparisons. -/

theorem axial_factor (a h x : ℝ) :
    (a-2*h*x)*a-(1-x)*a-2*(a-2*h*x) =
    a^2-(3+(2*h-1)*x)*a+4*h*x := by ring

theorem trial_slack (x y h : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hh : 0 ≤ h) (hu : h ≤ 1) :
    h*x*y*(2-x-y)/17 ≤ y/17 := by
  have a := mul_nonneg hh (sq_nonneg (1-x))
  have b := mul_nonneg (mul_nonneg hh hx) hy
  have c : h*x*(2-x-y) ≤ 1 := by linarith
  linarith [mul_le_mul_of_nonneg_right c hy]

theorem trial_gain (x y h : ℝ) :
    (2*h/9)*(1/3-1/17)*(x*(1-x)*y+y*(1-y)*x)
      - h*x*y*(2-x-y)/17 = h*x*y*(2-x-y)/459 := by ring

theorem schur_budget (d low high : ℝ) (hd : 0 ≤ d) (hu : 0 ≤ high) :
    d + 2*low ≤ 2*(d+low+high) := by linarith

theorem log_cancellation (r x y : ℝ) :
    let f := fun t : ℝ => -16*r*t*(3-t)-8*r^2*(3-t)^2
    f (x+y) - f x - f y + f 0 = 16*(1-(r-1)^2)*x*y := by
  dsimp
  ring

theorem finite_barrier (a b : ℝ) (hab : a ≤ b)
    (hb : b ≤ 1/2) : a*(1-a) ≤ b*(1-b) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hab)
    (show 0 ≤ 1-a-b by linarith)]

end TectYM.PlaquetteTwoAxisAudit
