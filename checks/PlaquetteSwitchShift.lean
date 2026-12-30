import Mathlib

namespace PlaquetteSwitchShift

theorem temporal (x : ℝ) :
    (-x/12 + x/16 + 3*x/24 - 4*x/16) = -7*x/48 := by ring

theorem cumulant :
    (4:ℝ)*12*(1/192 - (1/8)^2/2) = -1/8 := by norm_num

theorem loggedCube :
    -(2*3+4:ℝ)/24 - (-1/8) = -7/24 := by norm_num

theorem cut (a b c : ℝ) :
    (a/4 + b/4 + c/4) - (a+c)/12 = (a+c)/6 + b/4 := by ring

theorem rate (a b c : ℝ) :
    (2*a-b+c)-(a+c) = a-b := by ring

theorem exchange (q : ℝ) (h : 2*q^2 + 21*q - 27 = 0) :
    4*(q-1) = 8*q*(3-q)/27 := by linarith

theorem difference (q v L : ℝ) (h : 2*q^2+21*q-27 = 0) :
    4*(v-L)-8*((3-2*q)*v+q^2*L)/27 =
    (4-8*(3-2*q)/27)*(v-q*L) := by
  linear_combination (4*L/27)*h

theorem response (s v q L d : ℝ) (hn : L ≠ 0) (hd : d ≠ 0) :
    (v-q*s)/L = (v*d-q*s*d)/(L*d) := by
  field_simp

theorem denominator (x y b c : ℝ) :
    (1+b*x)*(y+(c-b*y)*x)-(y+c*x) = b*(c-b*y)*x^2 := by ring

theorem ordering (t C R : ℝ) (ht : 0 < t) (hc : C < -1346/1000)
    (hr : |R| ≤ t^2/1000) :
    C*t^2+R < -(1345/1000)*t^2 := by
  have hh := (abs_le.mp hr).2
  nlinarith [mul_lt_mul_of_pos_right hc (sq_pos_of_pos ht)]

end PlaquetteSwitchShift
