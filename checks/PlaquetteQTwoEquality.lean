import Mathlib

namespace TectYM.PlaquetteQTwoEquality

theorem characteristic (a b c r : ℝ) :
    (r+a)*(r+b)*(r+c) - (r+a)*b*c - (r+b)*a*c - (r+c)*a*b - 2*a*b*c =
      r^2*(r+a+b+c)-4*a*b*c := by
  ring

theorem mixed_numerator (a b c r : ℝ) :
    let s := a+b+c
    let k := s+r
    let h := 2*s+3*r
    c*(h-2*(k-b))*h + ((k-b+r)*h-3*r*(k-b))*(k-c) =
      k*(2*a*s+6*b*c+4*s*r+3*r^2) := by
  dsimp
  ring

theorem balanced_factor (a m r : ℝ) :
    r^2*(r+a+2*m)-4*a*m^2 = (r+2*m)*(r^2+a*r-2*a*m) := by
  ring

theorem sharp_constant (u : ℝ) :
    (4-u)^3*(u+2) ≤ 27*(u^2-4*u+6) := by
  have h : 0 ≤ (u-1)^2*((u-4)^2+18) := by positivity
  linarith only [h]

theorem rectangle (b c : ℝ) :
    2*(2*b*c+b+c)-(b+c)*(1+b)*(1+c) =
      b*(1-b)+c*(1-c)+b*c*(2-b-c) := by
  ring

theorem seam_discriminant (b c d : ℝ) :
    let w := d^2*(b-c)^2+4*b*c
    (4-2*d^2)*w - (2*d^2*(b-c)+4*c)*(-2*d^2*(b-c)+4*b)/2 =
      8*(1-d^2)*b*c := by
  dsimp
  ring

end TectYM.PlaquetteQTwoEquality
