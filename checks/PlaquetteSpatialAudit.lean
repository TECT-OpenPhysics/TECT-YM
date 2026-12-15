import Mathlib

noncomputable section
namespace TectYM.PlaquetteSpatialAudit

/- Finite implications only. Positivity and spectral bounds have analytic proofs. -/

theorem strict_peak (c f : ℝ) (hm : 0 < c+c-2*f) (hp : 0 < c+c+2*f) :
    |f| < c := by
  rw [abs_lt]
  constructor <;> linarith

theorem two_insertions (a b d g : ℝ) :
    (b+d)*g - (a+d)*g = (b-a)*g := by ring

theorem pure_fourth (x : ℝ) :
    (x^2 - 1)^2 - 4*x^2 + 2 = x^4 - 6*x^2 + 3 := by ring

theorem mixed_fourth (x y : ℝ) :
    (1 - x^2)*(1 - y^2) = x^2*y^2 - x^2 - y^2 + 1 := by ring

theorem positive_tail (m r b : ℝ) (hb : 0 < b)
    (hm : b ≤ m) (hr : |r| ≤ b/2) : 0 < m + r := by
  obtain ⟨h, _⟩ := abs_le.mp hr
  linarith

theorem first_pair (a w h f d : ℝ) (hw : 0 ≤ w) (hh : 0 ≤ h) (hd : 0 ≤ d)
    (ha : w*h/4 ≤ a) (hf : 8*d ≤ f) :
    4*w*h*d ≤ 2*a*f := by
  calc
    _ = 2 * (w*h/4) * (8*d) := by ring
    _ ≤ _ := by
      have ha0 : 0 ≤ a := le_trans (by positivity) ha
      gcongr

end TectYM.PlaquetteSpatialAudit
