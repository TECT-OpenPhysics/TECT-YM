import Mathlib

namespace TectYM.PlaquetteTripleRadius

theorem plane_gap (q : ℝ) :
    ((q+2-1/40)/2-1)*((q+2-1/40)/2-q-1/16)-1/16 =
      (17/10-q)*(q-1/2)/4 + 1/3200 + (17/10-q)*13/160 := by
  ring

theorem contrast_gain (a b c d a' b' c' d' u e : ℝ)
    (base : 0 ≤ a+b-c-d) (full : a-u ≤ a') (axis : b-u/2 ≤ b')
    (left : c' ≤ c-e*u) (right : d' ≤ d-e*u) :
    (2*e-3/2)*u ≤ a'+b'-c'-d' := by
  linarith

theorem rank_reduction (b t o p x : ℝ) :
    8*b*x + t*(o*(2-4*x)+p*(4*x-4)) =
    4*(2*(b+t*p)-t*(p+o))*x + t*(2*o-4*p) := by
  ring

theorem log_feedback (a b h : ℝ) :
    (a^2+h)-a*b-a^2/2 = h+a^2/2-a*b := by
  ring

theorem seam_coefficient (o p v h a b : ℝ) :
    4*(o+p+512*(v-h)) + 32*256*(h+a^2/2-a*b) =
      256*((o+p)/64+24*h+8*v+16*a^2-32*a*b) := by
  ring

theorem final_margin (v : ℝ) (lo : 0 ≤ v) (hi : v ≤ 1/9) :
    1 < 2+18*v-49*(421/100)*v^2-1/1000 := by
  nlinarith [mul_nonneg lo (sub_nonneg.mpr hi)]

end TectYM.PlaquetteTripleRadius
