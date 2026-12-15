import Mathlib

noncomputable section
namespace TectYM.MomentumAudit

/- The analytic contour, moment and representation estimates are hypotheses. -/

theorem right_cost (b r : ℝ) (h : b - r ≠ 0) :
    1/2 + r/(b-r) = (b+r)/(2*(b-r)) := by
  field_simp
  ring

theorem dual (g v l c : ℝ) (hc : c ≠ 0) :
    (g*c - l*v)/c^2 = (g - (l/c)*v)/c := by
  field_simp

theorem projection_corner {A : Type*} [Ring A] (p d : A)
    (hp : p * p = p) (hd : d * p + p * d = d) :
    p * d * p = 0 := by
  have h := congrArg (fun x => p * x * p) hd
  change p * (d * p + p * d) * p = p * d * p at h
  rw [mul_add, add_mul, ← mul_assoc p p d, hp, ← mul_assoc p d p,
      mul_assoc (p * d) p p, hp] at h
  exact add_left_cancel (h.trans (add_zero _).symm)

theorem weight_loss (s : ℝ) (hu : s ≤ 1/2^62) :
    1280 * 2 * 462 * (s*2^17)^2 / (1-s*2^17) ≤ 2^55*s^2 := by
  have hp : 0 < 1-s*2^17 := by linarith
  apply (div_le_iff₀ hp).2
  have hh := mul_le_mul_of_nonneg_right hu (sq_nonneg s)
  nlinarith [sq_nonneg s]

theorem small_tail (x y a b : ℝ) (hx : x ≤ a/2^20) (hy : y ≤ b/2^20) :
    2*(x+y) ≤ (a+b)/2^19 := by linarith

theorem energy_drop (a b x y : ℝ) (ha : 0 ≤ a) (hb : 0 < b)
    (hx : |x| ≤ (12*(a+b))/2^19) (hy : |y| ≤ (12*(a+b))/2^19) :
    0 < (1/16 - 1/2^18)*(12*(a+b)) ∧
    (1/16 - 1/2^18)*(12*(a+b)) ≤ (8*a+6*b)/8+x-y := by
  constructor
  · linarith
  · linarith [(abs_le.mp hx).1, (abs_le.mp hy).2]

end TectYM.MomentumAudit
