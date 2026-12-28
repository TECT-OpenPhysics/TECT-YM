import Mathlib

/- Algebra used in the independent strip check. -/
namespace TectYM.PlaquetteStripAudit

theorem pivot_det (a b c d e f g h i : ℝ) :
    (e*a-b*d)*(e*i-h*f) - (e*c-b*f)*(e*g-h*d) =
    e*(a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)) := by ring

theorem metric (x b c p r z : ℝ) (hp : p^2*b = c) (hr : r^2*(b+c)=b) :
    b*(r^2*(x + p^2*x)-x)*z = 0 := by
  linear_combination x*z*hr + r^2*x*z*hp

theorem feedback (b p x t v w : ℝ) :
    (b+x-t)*(-b*p^2 + x*p^2) + (b*p+v)*(b*p+w) =
    (b+x-t)*(p*(v+w)+p^2*t) + (v-p*(x-t))*(w-p*(x-t)) := by ring

theorem determinant (t x y z : ℝ) :
    (t-x)*(t-y)-z = (t-(x+y)/2)^2-(((x-y)/2)^2+z) := by ring

theorem reciprocal (b c : ℝ) (hb : 0 < b) (hc : 0 < c) :
    1 / (1/b+1/c) = b*c/(b+c) := by
  field_simp
  ring

theorem slope_poly (x : ℝ) :
    (8+12*x+3*x^2)^2 - 64*(1+x)^3 = x^3*(8+9*x) := by ring

theorem slope_large (x : ℝ) :
    (8+12*x+3*x^2)^2 - 9*x*(1+x)^3 = 64+183*x+165*x^2+45*x^3 := by ring

theorem retained (b c : ℝ) :
    2*(b+c+2*b*c)-(1+b)*(1+c)*(b+c) =
      (b+c)*(1-b)*(1-c)+2*b*c*(2-b-c) := by ring

theorem saving (d t w u v s m r : ℝ)
    (hd : 0 < d) (hu : 0 ≤ u) (hv : 0 ≤ v) (hv' : v ≤ 1/9)
    (hs : 2+18*v ≤ s) (hm : -(421/100)*v^2 ≤ m)
    (ht : t ≤ (1000/999)*u) (hw : w = d+u)
    (hr : r ≤ (72/100000)*w) :
    333/100*d + 33/100*t < (5/3*s + 32*m)*d + u/3 - 4*r := by
  have h : 0 ≤ v*(1/9-v) := mul_nonneg hv (sub_nonneg.mpr hv')
  have he : 0 ≤ 5/3*s + 32*m - 10/3 := by linarith
  linarith [mul_nonneg he hd.le]

end TectYM.PlaquetteStripAudit
