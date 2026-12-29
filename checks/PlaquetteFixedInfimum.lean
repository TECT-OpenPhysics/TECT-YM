import Mathlib

/- Scalar consequences only. The spatial lift, spectral estimates and
   thermodynamic passage are analytic inputs in the accompanying note. -/
namespace PlaquetteFixedInfimum

theorem normalization (d u c y z : ℝ) (h : u + c ≠ 0) :
    ((u + c) * d + y * z) / (u + c) = d + y * z / (u + c) := by
  field_simp

theorem originSlopes :
    -(16 / 81 : ℝ) + (16 / 27) / 2 = 8 / 81 ∧
    (16 / 27 : ℝ) * (1 / 2 + 1 / 6) / 2 = 16 / 81 := by
  norm_num

theorem commonSlope (k h e : ℝ) (kl : 565/1000 < k) (ku : k < 642/1000)
    (hl : 12/100 < h) (hu : h < 22/100) (he : |e| ≤ 1/10^9) :
    6/100 < k*h + e ∧ k*h + e < 15/100 := by
  obtain ⟨el, eu⟩ := abs_le.mp he
  constructor
  · nlinarith [mul_pos (sub_pos.mpr kl) (sub_pos.mpr hl)]
  · nlinarith [mul_pos (show 0 < k by linarith) (sub_pos.mpr hu)]

theorem transverseSlope (k h e : ℝ) (kl : 565/1000 < k) (ku : k < 642/1000)
    (hl : 1/2 + 12/100 < h) (hu : h < 32/63 + 22/100) (he : |e| ≤ 1/10^9) :
    17/100 < k*h/2 + e ∧ k*h/2 + e < 24/100 := by
  obtain ⟨el, eu⟩ := abs_le.mp he
  constructor
  · nlinarith [mul_pos (sub_pos.mpr kl) (sub_pos.mpr hl)]
  · nlinarith [mul_pos (show 0 < k by linarith) (sub_pos.mpr hu)]

theorem outerSurplus (x y r r₀ : ℝ) (hx : 0 ≤ x) (_hy : 0 ≤ y)
    (hb : 1/64 ≤ x + y) (hc : r₀ ≤ 16/27 + 1/10^12)
    (hr : 16/27 * (1 + x/8 + y/96) - 3/10^12 ≤ r) :
    r₀ + 7/100*x + 6/1000*y < r := by
  linarith

theorem stripSurplus (w r r₀ : ℝ) (hw : w ≤ 3)
    (hc : r₀ ≤ 16/27 + 1/10^12) (hr : 602/1000 ≤ r) :
    r₀ + w/400 < r := by
  linarith

theorem gridPassage (w r r₀ c : ℝ)
    (hg : r₀ + w/400 ≤ r) (hd : c - r₀ ≤ w/2000) :
    c + w/500 ≤ r := by
  linarith

theorem largePeriod (n : ℝ) (hn : 256 ≤ n) :
    (48/100 : ℝ)*10 < (6/1000)/64*n^2 := by
  nlinarith [sq_nonneg (n-256)]

theorem discard (i j : ℝ) (h : 5 ≤ i ∨ 15 ≤ j) :
    5 < 7/100 * 4*i^2 + 6/1000 * 4*j^2 := by
  rcases h with hi | hj
  · nlinarith [sq_nonneg j, sq_nonneg (i-5)]
  · nlinarith [sq_nonneg i, sq_nonneg (j-15)]

theorem excludeAway (w r c e : ℝ) (hr : c + w/500 ≤ r)
    (he : r < c + e) : w < 500*e := by
  linarith

end PlaquetteFixedInfimum
