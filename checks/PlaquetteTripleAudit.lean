import Mathlib

namespace TectYM.PlaquetteTripleAudit

theorem transformed_derivative (u : ℝ) :
    (1/2+u)^2-1/4 = u*(1+u) := by ring

theorem clock_word (l m r : ℝ) :
    (1/2+l)*(1/2+m)*(1/2+r)-((1/2+l)+(1/2+r))/12 =
    1/24+(l+r)/6+l*r/2+m*(1/2+l)*(1/2+r) := by ring

theorem double_difference (l r a : ℝ) :
    ((l+4*a)*(r+4*a)-(l+4*a)*r-l*(r+4*a)+l*r)/32 =
    a^2/2 := by ring

theorem log_contrast (u v a e : ℝ) :
    (u+4*a)*(v-4*e)+(u-4*a)*(v+4*e)-2*u*v = -32*a*e := by ring

theorem corner_total (p a e h v : ℝ) :
    p+32*(h+a^2/2)+8*(v-h)-32*a*e =
    p+24*h+8*v+16*a^2-32*a*e := by ring

theorem other_block (r a b w : ℝ) :
    (r-4*b)*(r+8*a+4*b+32*w)-r^2 =
    r*(8*a+32*w)-4*b*(8*a+4*b+32*w) := by ring

end TectYM.PlaquetteTripleAudit
