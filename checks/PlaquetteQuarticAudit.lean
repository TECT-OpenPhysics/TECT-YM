import Mathlib

noncomputable section
namespace TectYM.PlaquetteQuarticAudit

/- Auxiliary algebra. Analytic estimates and the Wilson interpretation are separate. -/

theorem axis_product (m l n b c : ℝ) :
    (m+2*l)^2+2*(n+b+c)^2 - ((m+2*l)-(n+b+c))^2*2/3 =
    ((m+2*l)+2*(n+b+c))^2/3 := by ring

theorem axis_feedback (m l n b c : ℝ) :
    ((m+2*n)*(m+2*l)+2*(l+b+c)*(n+b+c))/3 -
      ((m+2*l+2*(n+b+c))/3)^2 =
    2/9*(m+2*l-n-b-c)*(m+2*n-l-b-c) := by ring

theorem cubic_projection (a : ℝ) :
    (a/2)/6 - a/8 = -a/24 := by ring

theorem clock_log (x y : ℝ) :
    -(y-x^2/2) = -y+(-2*x)^2/8 := by ring

theorem stencil (a b c d t : ℝ) :
    let f := fun x : ℝ => a+b*x^2+c*x^4+d*x^6
    28*f 0 - 39*f t + 12*f (2*t) - f (3*t) = 72*c*t^4 := by
  dsimp
  ring

theorem mixed_margin (h e : ℝ) (hh : 1/10^26 ≤ h)
    (he : e ≤ h/10^11+1/10^29) :
    h/500 < (128/129)*(h/324-e/2)-1/10^38 := by
  linarith

end TectYM.PlaquetteQuarticAudit
