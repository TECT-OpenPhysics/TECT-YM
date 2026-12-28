import Mathlib

namespace TectYM.PlaquetteCommonAudit

theorem second_cut (r : ℝ) (h : r ≠ 0) (k : r ≠ 1) :
    1/(1-r) + 1/(1-1/r) - 1 = 0 := by
  field_simp
  ring

theorem mass_log (a b c : ℝ) :
    b + a*c + a^2 - a^2/2 = b + a*c + a^2/2 := by ring

theorem middle_balance (x y a b : ℝ) :
    (x+a)*(y+b)-x*(y+b)-(x+a)*y+x*y
    -2*((x+a)*(y+b)/2-x*(y+b)/2-(x+a)*y/2+x*y/2) = 0 := by ring

theorem root_identity (B C l d t : ℝ) :
    (l+d*B)*(l+d*C)-(d+t)^2*B*C =
      l^2+d*(B+C)*l-t*(2*d+t)*B*C := by ring

theorem error_identity (B C d t : ℝ) :
    (2*t*B*C)^2+d*(B+C)^2*(2*t*B*C)-t*(2*d+t)*B*C*(B+C)^2 =
      -t^2*B*C*(B-C)^2 := by ring

theorem coalescence (a b u v B C : ℝ) :
    (a*B)*(b*C)-(u*v)*(B*C) = (a*b-u*v)*B*C := by ring

theorem bracket_factor (B C : ℝ) :
    2*B*C*(1+B)*(1+C) + (B+C)*(1-B-C-3*B*C) =
      (1-B)*(1-C)*(B+C+2*B*C) := by ring

theorem log_terms (B C r : ℝ) :
    let f := fun x : ℝ => -16*r*(3-x)*x-8*r^2*x^2
    f (B+C)+f 2-f (B+1)-f (1+C) =
      16*(1-(r-1)^2)*(1-B)*(1-C) := by
  dsimp
  ring

theorem reserve (a b : ℝ) (hb : 0 < b)
    (h : 100000*b ≤ a) :
    3.88*b*a < 4*b*a - (10000*b^2+0.01*b*a) := by
  nlinarith [mul_le_mul_of_nonneg_right h hb.le]

end TectYM.PlaquetteCommonAudit
