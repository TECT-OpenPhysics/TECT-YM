import Mathlib

noncomputable section
namespace TectYM.PlaquetteJointAudit

/- Algebraic checks. The spatial and spectral hypotheses are external. -/

theorem short_step (N x k : ℤ) (hN : 5 ≤ N)
    (hl : -(N-2) ≤ x) (hr : x ≤ N-2) (hx : x = 1 + k*N) :
    x = 1 := by
  rcases lt_trichotomy k 0 with ha | ha | ha
  · have : k ≤ -1 := by omega
    nlinarith
  · simp [ha] at hx
    exact hx
  · have : 1 ≤ k := by omega
    nlinarith

theorem majority_margin (x g : ℝ) (hg : 0 ≤ g) (hx : g ≤ |x|) :
    4*((1+x)/2)*((1-x)/2) ≤ 1-g^2 := by
  have h := pow_le_pow_left₀ hg hx 2
  rw [sq_abs] at h
  nlinarith

theorem filtered_rate (x y v w d : ℝ)
    (hy : |y| ≤ 1) (h1 : |x*v-y*w| ≤ d) (h2 : |v-w| ≤ d) :
    |(x-y)*v| ≤ 2*d := by
  calc
    |(x-y)*v| = |(x*v-y*w) - y*(v-w)| := by ring_nf
    _ ≤ |x*v-y*w| + |y*(v-w)| := abs_sub _ _
    _ ≤ 2*d := by
      rw [abs_mul]
      nlinarith [abs_nonneg (v-w)]

theorem grid_absorption (u v b : ℝ) (hu : 1 ≤ u*v) (hb : 0 ≤ b) :
    b ≤ (u*b)*v := by
  nlinarith only [mul_le_mul_of_nonneg_right hu hb]

theorem cubic_average (a b c x y w : ℝ) :
    3*(a/3*x-w*b*y-w*c*x^2) = a*x-3*w*(b*y+c*x^2) := by ring

theorem gaussian_limit (a b c d w : ℝ) :
    a*(1/d)-3*w*(b*(3/d^2)+c*(1/d)^2) =
    a/d-3*w*(3*b+c)/d^2 := by ring

end TectYM.PlaquetteJointAudit
