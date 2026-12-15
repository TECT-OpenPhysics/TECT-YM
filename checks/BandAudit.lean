import Mathlib

noncomputable section
namespace TectYM.BandAudit

/- Algebraic checks under stated hypotheses only. -/

theorem doublet (x t : ℝ) (ht : 0 < t) (hu : t ≤ 13/10)
    (hx : 0 ≤ x) (h : x ≤ t/6) :
    x * (4/t + x) < 3/4 := by
  have h1 : x * (4/t) ≤ 2/3 := by
    rw [← mul_div_assoc]
    apply (div_le_iff₀ ht).2
    linarith
  have h2 : x ≤ 13/60 := by linarith
  nlinarith [mul_self_le_mul_self hx h2]

theorem local_sum (a b : ℝ) (hb : 0 ≤ b) (h : a^2 ≤ 16*b^2) :
    a ≤ 4*b := by
  by_contra! hc
  nlinarith [mul_pos (sub_pos.mpr hc) (show 0 < a+4*b by linarith)]

theorem graph (d : ℝ) (hd : d ≤ 1/256) :
    16/7*d*(1+1/32)^2 < 1/32 ∧ 32/7*d*(1+1/32) < 1 := by
  constructor <;> linarith

theorem second_derivative (p s : ℝ) (hs : 0 ≤ s)
    (h : p ≤ 128*(384 + 1536*40960/(2^21))*s + (3/4)^2*p) :
    p ≤ 131072*s := by linarith

theorem two_moments (v m w e : ℝ) (he : 0 ≤ e)
    (hv : v ≤ 1/4+e) (hm : 1/4-e ≤ m)
    (hw : m ≤ 73/128*v + (1+e/(2^23)-73/128)*w) :
    1/4-4*e ≤ w := by
  by_contra! h
  have hp : 0 < 1+e/(2^23)-73/128 := by linarith
  nlinarith only [he, hv, hm, hw, mul_lt_mul_of_pos_left h hp, sq_nonneg e]

theorem ratio_defect (x : ℝ) (hx : 0 ≤ x) (hu : x ≤ 1) (n : ℕ) :
    (n+1 : ℝ)*(1-x)*x^n ≤ 1-x^(n+1) := by
  induction n with
  | zero => simp
  | succ n ih =>
    push_cast
    have h : x^(n+1) ≤ x^n := by
      rw [pow_succ]
      exact mul_le_of_le_one_right (pow_nonneg hx n) hu
    have h' := mul_le_mul_of_nonneg_left h
      (show 0 ≤ ((n : ℝ)+1)*(1-x) by
        exact mul_nonneg (by positivity) (sub_nonneg.mpr hu))
    rw [pow_succ x (n+1)]
    linarith

end TectYM.BandAudit
