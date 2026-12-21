import Mathlib

noncomputable section
namespace TectYM.PlaquetteThreeAxis

theorem lower_det (h : ℝ) (hh : 0 ≤ h) :
    (1-1999*h/1000)*(1+170001*h/100000+11*h^2/5) + 29*h/100 ≤
      (1-h/100000)^2 := by
  nlinarith [sq_nonneg h, mul_nonneg hh (sq_nonneg h)]

theorem upper_det (h : ℝ) (hh : 0 ≤ h) (hu : h ≤ 53/100) :
    2*(1+h/100000)^2 + h/5 ≤
      (2-2001*h/1000)*(1+1199*h/1000+11*h^2/5) := by
  have hp : 0 ≤ h*(53/100-h)*(h+1/50) :=
    mul_nonneg (mul_nonneg hh (by linarith)) (by linarith)
  nlinarith [sq_nonneg h, show 0 ≤ (22011/5000:ℝ) * (h*(53/100-h)*(h+1/50)) by
    exact mul_nonneg (by norm_num) hp]

theorem pair_weight (x y z : ℝ) :
    x*y*(2-x-y)+y*z*(2-y-z)+z*x*(2-z-x) =
    x*(1-x)*(y+z)+y*(1-y)*(z+x)+z*(1-z)*(x+y) := by ring

theorem square_contrast (x y z : ℝ) :
    (x+y+z)^2-x^2-y^2-z^2 = 2*(x*y+y*z+z*x) := by ring

theorem joint_diagonal (x r h k : ℝ) :
    1-x+h*(2*x-(x+2-r))-k*(x+r) =
    (1-2*h)-(1-h+k)*x+(h-k)*r := by ring

theorem rate_product (o a c D J M N x p q : ℝ) :
    o^2*(c-D*x+N*(p+q))-(o-J*x)*(a+M*p)*(a+M*q) =
    o*(o*c-a^2)+(o^2*N-o*a*M)*(p+q)+(J*a^2-o^2*D)*x
    -o*M^2*p*q+J*x*(a*M*(p+q)+M^2*p*q) := by ring

end TectYM.PlaquetteThreeAxis
