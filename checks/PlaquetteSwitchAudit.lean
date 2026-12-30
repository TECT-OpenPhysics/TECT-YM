import Mathlib

namespace PlaquetteSwitchAudit

theorem pair :
    2 * (-(3+1:ℝ)*2/3) - 2*(-2) = -4/3 := by norm_num

theorem corner : (2:ℝ)*3+2+2 = 10 ∧ (2:ℝ)*4+4 = 12 := by norm_num

theorem logDisk : -(3+3+4:ℝ)/24 - (-1/8) = -7/24 := by norm_num

theorem cubic (z l v y w : ℝ) :
    z*(z-v*y)*(z-v*w) - l*((z-v*y)*(z-v*w) +
    (1-y)*z*(z-v*w)+(1-w)*z*(z-v*y)) =
    z^3-(3*l+(v-l)*(y+w))*z^2+
    (2*l*v*(y+w)+(v^2-2*l*v)*y*w)*z-l*v^2*y*w := by ring

theorem mixed (l v h : ℝ) (hl : 0 < l)
    (hh : 9*l^2*h + 12*l*(v/3-l)^2 +
      2*(-6*l*(v-l)+2*l*v)*(v/3-l) + 3*l*(v^2-2*l*v) - l*v^2 = 0) :
    27*l*h = 2*v*(3*l-v) := by
  apply mul_left_cancel₀ (ne_of_gt hl)
  linear_combination 3*hh

theorem numerator (l v : ℝ) :
    27*l*(4*(v-l))-8*v*(3*l-v) = 4*(2*v^2+21*l*v-27*l^2) := by ring

theorem tie (u : ℝ) (hu : 27*u^2+12*u-23 = 0) :
    2*(2:ℝ)^2+21*(1+u)*2-27*(1+u)^2 = 0 := by
  linear_combination -1*hu

theorem slope (l v a b : ℝ) :
    4*(4*v*b+21*(a*v+l*b)-54*l*a) =
    108*l*(b-a)+108*a*(v-l)-8*b*(3*l-v)-8*v*(3*a-b) := by ring

theorem uniform (t r p : ℝ) (hx : t^2 ≤ 1/2^122)
    (hr : |r| ≤ 2^96*t^4) (hp : |p| ≤ 2^80*t^4) :
    |p-r| ≤ t^2/2^25 := by
  calc
    _ ≤ |p| + |r| := abs_sub _ _
    _ ≤ 2^80*t^4+2^96*t^4 := add_le_add hp hr
    _ ≤ t^2/2^25 := by
      nlinarith [mul_le_mul_of_nonneg_left hx (sq_nonneg t)]

theorem separation (c e t : ℝ) (ht : 0 < t) (hc : c < -134641986/100000000)
    (he : |e| ≤ t^2/2^25) :
    c*t^2+e < -(13464198/10000000)*t^2 := by
  have hu := (abs_le.mp he).2
  nlinarith [mul_lt_mul_of_pos_right hc (sq_pos_of_pos ht), sq_pos_of_pos ht]

end PlaquetteSwitchAudit
