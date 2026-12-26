import Mathlib

namespace TectYM.PlaquetteShiftedCost

theorem shared_product (x a b r : ℝ) :
    x*r-a*b = x*(r+x-a-b)-(x-a)*(x-b) := by ring

theorem common_pole (a x y : ℝ) :
    (x+y)*(a-x)*(a-y)-x*(a-x-y)*(a-y)-y*(a-x-y)*(a-x) =
      x*y*(2*a-x-y) := by ring

theorem decreasing_term (a q v d e : ℝ) :
    v*(a-q-d)*(a-q*v-e)-v*(a-q-e)*(a-q*v-d) =
      q*v*(1-v)*(e-d) := by ring

theorem square_contrast (x y z : ℝ) :
    (x+y+z)^2+x^2-(x+y)^2-(x+z)^2 = 2*y*z := by ring

theorem seam_expansion (o c A l n i k m j x p q : ℝ) :
    (o-l*k*x)*(c+l*(n*(p+q)-i*x))-
    (A+l*(m*p-j*x))*(A+l*(m*q-j*x)) =
    o*c-A^2+l*((o*n-A*m)*(p+q)+(2*A*j-o*i-c*k)*x) +
    l^2*((k*i-j^2)*x^2+(m*j-k*n)*x*(p+q)-m^2*p*q) := by ring

theorem corner_product (a b L w m : ℝ) :
    (1-4*a-3*m*b)*(1+8*L-4*a-32*w)-(1-m*b)^2 =
    8*(L-a)-32*w-m*b-(4*a+3*m*b)*(8*L-4*a-32*w)-(m*b)^2 := by ring

end TectYM.PlaquetteShiftedCost
