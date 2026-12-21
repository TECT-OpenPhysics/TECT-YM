import Mathlib

noncomputable section
namespace TectYM.PlaquettePlaneAudit

theorem cycle_difference (p q : ℝ) :
    p^2+q^2-2*p*q = (p-q)^2 := by ring

theorem exchange_balance (b c s : ℝ) (hs : b*s^2=c) :
    b*s*s = c := by nlinarith [hs]

theorem upper_cost (r x : ℝ) :
    -2*r^2+4*x*r ≤ 2*x^2 := by
  nlinarith [sq_nonneg (r-x)]

theorem joint_margin (t u a b : ℝ) (ht : 1/3 ≤ t) (hu : t ≤ 2/3)
    (hs : u^2 ≤ 1/3) :
    (9/100)*(2*a^2+b^2) ≤ t*a^2+(1-t)*b^2-u*a*b := by
  have hsq : (u*b)^2 ≤ 1/3*b^2 := by
    nlinarith [mul_le_mul_of_nonneg_right hs (sq_nonneg b)]
  have hl : (9/100)*(2*a^2+b^2) ≤ 1/3*a^2+2/3*b^2-u*a*b := by
    nlinarith [sq_nonneg (3/10*a-u*b), sq_nonneg a, sq_nonneg b]
  have hr : (9/100)*(2*a^2+b^2) ≤ 2/3*a^2+1/3*b^2-u*a*b := by
    nlinarith [sq_nonneg (4/5*a-u*b), sq_nonneg a, sq_nonneg b]
  nlinarith [mul_le_mul_of_nonneg_left hl (show 0 ≤ 2/3-t by linarith),
    mul_le_mul_of_nonneg_left hr (show 0 ≤ t-1/3 by linarith)]

theorem log_budget (o r g e : ℝ) :
    (g-e)*r-(g-9/100+e)*o = (9/100-2*e)*o+(g-e)*(r-o) := by ring

theorem thin_route (x y h : ℝ) (hx : x ≤ 1/100000)
    (hy : y ≤ 1) (hp : 0 ≤ y) (hh : h ≤ 1)
    (hg : 3-x-y-2*h*y < 98/100) :
    1/2 < h ∧ 2/3 < y := by
  constructor
  · by_contra! he
    nlinarith [mul_le_mul_of_nonneg_right he hp]
  · nlinarith [mul_le_mul_of_nonneg_right hh hp]

end TectYM.PlaquettePlaneAudit
