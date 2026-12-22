import Mathlib

namespace TectYM.PlaquetteMarginalAudit

theorem contrast (o a b r : ℝ) :
    o*r-a*b = o*(r+o-a-b)-(o-a)*(o-b) := by ring

theorem trial_margin (h q : ℝ) :
    2*h*q/45 - (1+1/6)*(h*q/28) = h*q/360 := by ring

theorem rescale (A h M : ℝ) (hi : A*(1-M) = 2*h) :
    1-2*h+(1-M)*(A-1) = M := by linarith

theorem pair_square (b x h : ℝ) :
    b^2*(1-x)+(1-2*h)^2*x^2/4-(b-x/2)^2 =
      b*(1-b)*x-h*(1-h)*x^2 := by ring

theorem isolated (h d x : ℝ) :
    2-2*h-3*d*h+(h-(1-h/100))*x-(1-x/2)*(2-2*h-4*d*h) =
      d*h+(1/100-2*d)*h*x := by ring

theorem lower_budget (h x r e : ℝ) :
    (1-x)*(1-1999*h/1000) -
      (1-2*h+2*e*h-(1-2*h+e*h)*x+(37/10*h+22/10*h^2)*r) =
    h*((1-x)/1000-e*(2-x)-(37/10+22/10*h)*r) := by ring

end TectYM.PlaquetteMarginalAudit
