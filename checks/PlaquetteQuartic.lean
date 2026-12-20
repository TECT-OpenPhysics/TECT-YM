import Mathlib

noncomputable section
namespace TectYM.PlaquetteQuartic

/- Algebraic checks only. The analytic inputs are in the accompanying note. -/

theorem doublet (l m x y g : ℝ) :
    l*(x/g)+m*(y/g) = (l*x+m*y)/g := by ring

theorem variance (x y z : ℝ) (hs : x+y+z=1) :
    (x-1/3)^2+(y-1/3)^2+(z-1/3)^2 = x^2+y^2+z^2-1/3 := by
  linear_combination (-2/3) * hs

theorem angular_slope (h : ℝ) :
    3+4*h+(4*h-3)^2 = 16*(h-5/8)^2+23/4 := by ring

theorem mixing_error (l r e f : ℝ) :
    (l+e)*(r+f)-l*r = l*f+e*r+e*f := by ring

theorem negative_quartic (x y z : ℝ) (hx : 1/432-1/6000 ≤ x)
    (hy : 0 < y) (hu : y ≤ 129/128) (hz : z ≤ 1/100000) :
    -x/y+z < -(1/500) := by
  have ht : 1/500+1/100000 < x/y := by
    rw [lt_div_iff₀ hy]
    linarith
  rw [neg_div]
  linarith

theorem grid_difference (b c v : ℝ) :
    (b*(2*v)^2+c*(2*v)^4)-4*(b*v^2+c*v^4) = 12*c*v^4 := by ring

end TectYM.PlaquetteQuartic
