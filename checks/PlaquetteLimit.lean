import Mathlib

noncomputable section
namespace TectYM.PlaquetteLimit

/- Scalar consequences only. The local integration, positive operator
comparison, limiting measures and spectral representation are analytic. -/

theorem haar_center (m : ℝ) :
    (1/4 : ℝ) ≤ 1/4 + m^2 := by
  nlinarith [sq_nonneg m]

theorem spatial_margin (s t u : ℝ) (hs : 6*s+t ≤ 1729/1000)
    (hu : 0 ≤ u) (hu2 : u^2 = 12) : 12*s+2*t < u := by
  have h : (346/100 : ℝ) < u := by
    by_contra! hn
    nlinarith
  linarith

theorem local_ratio (k d n den top : ℝ)
    (hd : 0 < den) (ht : den ≤ top)
    (hn : k^4*d^2*(1/4)*top ≤ n) :
    k^4*d^2/4 ≤ n/den := by
  apply (le_div_iff₀ hd).mpr
  nlinarith only [hn, mul_nonneg (show 0 ≤ k^4*d^2 by positivity) (sub_nonneg.mpr ht)]

theorem spectral_window (m v w c r : ℝ)
    (hc : 0 < c) (hr : c ≤ r) (hv : v ≤ 1)
    (hm : c ≤ m) (hw : m ≤ (c/2)*(v-w)+r*w) :
    c/(2*r-c) ≤ w := by
  apply (div_le_iff₀ (by linarith : 0 < 2*r-c)).mpr
  nlinarith [mul_le_mul_of_nonneg_left hv hc.le]

theorem moment_floor (c w m : ℝ) (n : ℕ) (hc : 0 ≤ c)
    (hw : 0 < w) (hm : w * (c/2)^n ≤ m) : 0 < m ∨ c = 0 := by
  rcases hc.eq_or_lt with he | h
  · exact Or.inr he.symm
  · exact Or.inl (lt_of_lt_of_le (by positivity) hm)

theorem momentum (v p a C : ℝ) (hv : 0 < v)
    (hp : v^2 * a ≤ p) (hb : p ≤ C*v) : a ≤ C/v := by
  apply (le_div_iff₀ hv).mpr
  apply le_of_mul_le_mul_right _ hv
  nlinarith

end TectYM.PlaquetteLimit
