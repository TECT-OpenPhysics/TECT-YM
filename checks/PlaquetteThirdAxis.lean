import Mathlib

namespace TectYM.PlaquetteThirdAxis

theorem group_balance (d a b x y : ℝ)
    (he : d = a*(x-d)+b*(y-d)) :
    (1+a+b)*d = a*x+b*y := by linarith

theorem group_floor (d q t : ℝ) (hd : 0 ≤ d) (ht : t ≤ 1/6)
    (hx : q/27 ≤ (1+t)*d) : 2*q/63 ≤ d := by
  nlinarith [mul_le_mul_of_nonneg_right ht hd]

theorem balanced_flow (a b c d e f x y z : ℝ)
    (ha : a+b = c+e) (hb : c+d = a+f) :
    a*(y-x)+b*(z-x)+c*(x-y)+d*(z-y)+e*(x-z)+f*(y-z) = 0 := by
  linear_combination (z-x)*ha + (z-y)*hb

theorem stationary_loss (h P D : ℝ) :
    1+h/3-((1-h)*P+h*(1-P)+P*(D-1)) =
      1-2*h/3-P*(D-2*h) := by ring

theorem tilt (h x p b : ℝ) :
    2-x+h*(x-1+p)+b*p-(2-h-(1-h/100)*x+(h+b+h/20)*p) =
    99*h*x/100-h*p/20 := by ring

theorem product (o a c L d j x m n p q : ℝ) :
    o*(c+4*L*(n*(p+q)-d*x))-(a+4*L*(m*p-j*x))*(a+4*L*m*q) =
    o*c-a^2+4*L*((o*n-a*m)*(p+q)+(a*j-o*d)*x)-16*L^2*m*q*(m*p-j*x) := by
  ring

end TectYM.PlaquetteThirdAxis
