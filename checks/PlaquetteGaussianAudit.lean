import Mathlib

noncomputable section
namespace TectYM.PlaquetteGaussianAudit

/- Finite algebra for the saddle comparison. No spectral hypotheses proved here. -/

theorem perron_power (m r : ℝ) (n : ℕ) :
    (m / r)^n = m^n / r^n := div_pow m r n

theorem contour_margin (b f i j : ℝ) (hb : 0 < b)
    (hf : b ≤ f) (hi : i ≤ b/4) (hj : j ≤ b/4) :
    0 < f-i-j ∧ b/2 ≤ f-i-j := by
  constructor <;> linarith

theorem saddle_square (d u h : ℝ) :
    (d*u)*h - d*h^2/2 = d*u^2/2 - d*(h-u)^2/2 := by ring

theorem saddle_six (d g : ℝ) (hd : 0 < d) :
    g*(g/d) - d*(g/d)^2/2 = g^2/(2*d) := by
  field_simp
  ring

theorem pure_trace (a b x : ℝ) :
    a - 3*b - a*x^2 + (12*b*x^2)/2 - b*x^4 =
      a*(1-x^2) - b*(x^4-6*x^2+3) := by ring

theorem mixed_trace (c x y : ℝ) :
    -c + c*(2*x^2+2*y^2)/2 - c*x^2*y^2 =
      -c*(1-x^2)*(1-y^2) := by ring

end TectYM.PlaquetteGaussianAudit
