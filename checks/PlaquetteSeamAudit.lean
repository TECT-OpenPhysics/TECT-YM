import Mathlib

noncomputable section
namespace TectYM.PlaquetteSeamAudit

theorem quotient (g m q f l : ℝ) :
    (g*f*l-q*(m*f)*l)=(g-q*m)*f*l := by ring

theorem graph_feedback (c d v y : ℝ) (hc : c ≠ 0) :
    (y + v / c - d / c * (d / c)) / c =
      y / c + v / c^2 - d^2 / c^3 := by
  field_simp [hc]

theorem disconnected (m n v : ℝ) (hv : v ≠ 0) :
    (v*n)*(v*m)/v - v*m*n = 0 := by
  apply sub_eq_zero.mpr
  exact (div_eq_iff hv).mpr (by ring)

theorem crossing_margin (u : ℝ) (hu : 1 - (1:ℝ)/10^18 ≤ u) :
    80 - (1:ℝ)/10^14 < 16+64*u^2 := by
  nlinarith [sq_nonneg (u-1)]

theorem product_error (x e : ℝ) (hx : 0 ≤ x) (hm : x ≤ 36)
    (lo : -(1:ℝ)/10^18 ≤ e) (hi : e ≤ (1:ℝ)/10^18) :
    |(x+e)^2-x^2| ≤ 73*(1:ℝ)/10^18 := by
  rw [show (x+e)^2-x^2 = e*(2*x+e) by ring, abs_mul]
  have a : |e| ≤ (1:ℝ)/10^18 := abs_le.mpr ⟨by linarith,hi⟩
  have b : |2*x+e| ≤ 73 := abs_le.mpr (by constructor <;> linarith)
  nlinarith [mul_le_mul a b (abs_nonneg _) (by norm_num : (0:ℝ) ≤ 1/10^18)]

theorem large_clock (r a d p : ℝ) (hp : 0 < p) (ht : p < (1:ℝ)/1000)
    (hr : 127/128 ≤ r) (hd : 8*p/5 ≤ r-2*a+d)
    (ha : |r-a| ≤ 11*p) : 7*p/5 < r*d-a^2 := by
  have hs : (r-a)^2 ≤ (11*p)^2 := by
    nlinarith [sq_abs (r-a), mul_self_le_mul_self (abs_nonneg (r-a)) ha]
  have h := mul_le_mul hr hd (by linarith) (by linarith)
  nlinarith [mul_pos hp (sub_pos.mpr ht)]

end TectYM.PlaquetteSeamAudit
