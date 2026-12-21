import Mathlib

noncomputable section
namespace TectYM.PlaquetteThinAxis

theorem tilt (h : ℝ) :
    let q := 2*h/3-1/2
    (-2+h-2*q = -(1+h/3) ∧ -h-1/2+q = -(1+h/3)) := by
  dsimp
  constructor <;> ring

theorem joint_loss (a b u h : ℝ) :
    (1+h/3)*(2*a^2+b^2)-(2*a^2+u*a*b+h*b^2) =
    (2*h/3)*a^2+(1-2*h/3)*b^2-u*a*b := by ring

theorem square_margin (t u : ℝ) (ht : 1/3 ≤ t) (hu : t ≤ 2/3)
    (hb : u^2 ≤ 1/3) :
    1/100 < (t-4/25)*(1-t-2/25)-u^2/4 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr ht) (sub_nonneg.mpr hu)]

theorem certificate (t u a b : ℝ) :
    4*(t-4/25)*((t-4/25)*a^2+(1-t-2/25)*b^2-u*a*b) =
    (2*(t-4/25)*a-u*b)^2+
      4*((t-4/25)*(1-t-2/25)-u^2/4)*b^2 := by ring

theorem product (o r x y : ℝ) :
    o*r-x*y = y*(o-x)-o*(y-r) := by ring

theorem coverage (x y h : ℝ) (hx : 0 ≤ x) (hy : x ≤ y)
    (hh : h ≤ 1) (hfail : 3-x-y-2*h*y < 98/100) :
    1/2 < y := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hh) (le_trans hx hy)]

end TectYM.PlaquetteThinAxis
