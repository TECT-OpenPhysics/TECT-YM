import Mathlib

/- Algebraic checks of the second proof. Analytic and gauge inputs remain external. -/
namespace TectYM.PlaquetteAllAudit

theorem balanced (z : ℝ) :
    54*(2*z^2*(1-z*(1-z))+6*((1-z)/2)^2+4*z*(1-z)-(z*(1-z))^2)
        -8*(2+z*(1-z))^3 =
    (z+1)^2*(2*z-1)^2*((z-2)^2*2+9) := by ring

theorem numerator (z h : ℝ) :
    2*z^2*(1-2*z*h)+6*h^2+4*(2*z*h)-(2*z*h)^2 =
    2*z^2+4*z*(2-z^2)*h+(6-4*z^2)*h^2 := by ring

theorem increment (b c : ℝ) :
    2*(2*b*c+b+c)-(b+c)*(1+b)*(1+c) =
    b*(1-b)+c*(1-c)+b*c*(2-b-c) := by ring

theorem residual (r e t a b c : ℝ) :
    (r+e)^2*(t+r+e)-r^2*(t+r)+a*(r+e)^2+b*(r+e)+c =
    r*(2*t+3*r)*e+(t+3*r+e)*e^2+a*(r+e)^2+b*(r+e)+c := by ring

theorem minor (a b c x y : ℝ) :
    (a*b+x)*(c^2+y)+(a*c)*(b*c) =
    2*a*b*c^2+x*c^2+y*(a*b+x) := by ring

theorem cofactor (x y p q : ℝ) (hx : 0 ≤ x)
    (h : x ≤ 2*y) (hs : x*y=p*q) : x^2 ≤ 2*p*q := by
  rw [mul_assoc 2 p q, ← hs]
  nlinarith [mul_le_mul_of_nonneg_left h hx]

theorem imbalance (v z h : ℝ) :
    v^3*(2*z^2+4*z*(2-z^2)*h+(6-4*z^2)*h^2) =
    v^3*2*z^2+v^2*4*z*(2-z^2)*(v*h)+v*(6-4*z^2)*(v*h)^2 := by ring

theorem radical (x : ℝ) :
    (8+12*x+3*x^2)^2-9*x*(1+x)^3 =
    64+183*x+165*x^2+45*x^3 := by ring

theorem clock (v s m : ℝ) (hv : 0 ≤ v) (hw : v ≤ 1/9)
    (hs : 2+18*v ≤ s) (hm : -(421/100)*v^2 ≤ m) :
    286/100 ≤ 143/100*s+32*m := by
  nlinarith [mul_nonneg hv (sub_nonneg.mpr hw)]

theorem inner (d p q : ℝ) (hd : 0 < d) (hp : 0 ≤ p)
    (hq : 999/1000*p ≤ q) :
    285/100*d+602/1000*p < 286/100*d+57/100*(106/100)*q-144/100000*(q+d) := by
  linarith

theorem outer (d p q : ℝ) (hd : 0 < d)
    (hq : 999/1000*p ≤ q) (hc : d ≤ (235/10000000000)*p) :
    285/100*d+588/1000*p < 16/27*q-132002*d := by
  linarith

end TectYM.PlaquetteAllAudit
