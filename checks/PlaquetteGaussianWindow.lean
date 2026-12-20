import Mathlib

noncomputable section
namespace TectYM.PlaquetteGaussianWindow

/- Scalar checks for the relative Gaussian expansion. -/

theorem relative_error (x g d b : ℝ) (hg : 0 < g)
    (hd : |x-g| ≤ d) (h : d ≤ b*g) :
    |x/g-1| ≤ b := by
  rw [div_sub_one hg.ne', abs_div, abs_of_pos hg, div_le_iff₀ hg]
  exact hd.trans h

theorem positive_signal (x g : ℝ) (hg : 0 < g)
    (h : |x/g-1| ≤ 1/2) : g/2 ≤ x := by
  have t : 1/2 ≤ x/g := by linarith [(abs_le.mp h).1]
  have := (le_div_iff₀ hg).mp t
  linarith

theorem depth_budget (r a : ℝ) (h : a^2/2+1 ≤ r) :
    a^2/2-(r+1) ≤ -2 := by linarith

theorem first_product (w a b c d h : ℝ) :
    (w+a*h+b*h^2)*(1-c*h+d*h^2) =
      w+(a-w*c)*h+(b-a*c+w*d)*h^2+(a*d-b*c)*h^3+b*d*h^4 := by ring

theorem gaussian_shift (v y : ℂ) :
    -(v-Complex.I*y)^2/2 - Complex.I*y*(v-Complex.I*y) =
      -v^2/2-y^2/2 := by
  have hi : Complex.I^2 = -1 := Complex.I_sq
  linear_combination (y^2/2) * hi

theorem quartic_gain (s n : ℝ) (hn : 0 < n) (hs : s^4 ≤ n) :
    s^4/n ≤ 1 := (div_le_one hn).mpr hs

end TectYM.PlaquetteGaussianWindow
