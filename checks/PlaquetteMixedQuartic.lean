import Mathlib

noncomputable section
namespace TectYM.PlaquetteMixedQuartic

/- Algebraic consequences only. Analytic and geometric inputs are in the note. -/

theorem quintic_projection :
    (5:ℝ)/16/120 - (1/2)/6/8 + (1/8)^2 - (1/8)/24 = 1/384 := by
  norm_num

theorem cube_multiplicity :
    (2*5+4:ℝ)/384 + (3*3+8*3+6)/24^2 = 5/48 := by
  norm_num

theorem incidence_square (x y l d : ℝ) :
    l*x*y - 4*x*y + 4*d - 10*d =
    (l-4)*(x*y-2*d)+(2*l-14)*d := by ring

theorem mixed_log (b u r : ℝ) :
    2*b^2*r - (b+u)^2 - b^2*r^2 =
    -(b^2*(r-1)^2 + 2*b*u + u^2) := by ring

theorem mixed_contrast (h : ℝ) :
    3*(4+4*h/3) - (12-12*h+32*h^2/3) = 16*h*(1-2*h/3) := by ring

theorem strict_sign (x y h m : ℝ) (hx : 0 ≤ x)
    (hh : h ≤ 1)
    (hm : x/9*(1-2*h/3) + y - m < (x+y)/100000) :
    x/28 + 99999*y/100000 < m := by
  nlinarith [mul_nonneg hx (sub_nonneg.mpr hh)]

end TectYM.PlaquetteMixedQuartic
