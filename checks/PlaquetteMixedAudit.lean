import Mathlib

noncomputable section
namespace TectYM.PlaquetteMixedAudit

/- Scalar checks for the cut, character, form factor and spectral calculations. -/

theorem cut_count (i j k : ℕ) (h : 2*(i+j+k) ≤ 10) :
    i+j+k ≤ 5 := by omega

theorem haar_recursion (b c : ℝ) (hb : 6*b = -1/4) (hc : 8*c = -b/2) :
    14*c + 39*b^2 = 5/48 := by
  have e : b = -1/24 := by linarith
  rw [e] at hc ⊢
  linarith

theorem box_factor (x y z : ℝ) :
    (x^2-2)*(x*y) + (y*x)*(y^2-2) + (z*x)*(z*y)
      = (x^2+y^2+z^2-4)*x*y := by ring

theorem cross_feedback (a b : ℝ) :
    ((2*a)*(-b)+(-a)*(2*b)+(-a)*(-b))/27 = -a*b/9 := by ring

theorem reference (a l : ℝ) :
    9*l^2-(4*a-3*l)^2 = 24*a*l-16*a^2 := by ring

theorem log_bound (a w h u m : ℝ) (ha : 0 ≤ a) (hw : 0 < w)
    (hh : h ≤ 1) (hu : u ≤ (a+w)/10^11)
    (hm : a/9*(1-2*h/3) + w - m ≤ u) :
    a/28 + 99999*w/100000 < m := by
  nlinarith [mul_nonneg ha (sub_nonneg.mpr hh)]

end TectYM.PlaquetteMixedAudit
