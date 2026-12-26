import Mathlib

namespace TectYM.PlaquetteTripleRate

theorem central_cut (u v : ℝ) :
    1/4 + u/2 + v/2 + u*v = (1/2+u)*(1/2+v) := by ring

theorem no_middle (u v a : ℝ) :
    ((u+4*a)*(v+4*a)-(u+4*a)*v-u*(v+4*a)+u*v)/16 =
    a^2 := by ring

theorem feedback (u v a e : ℝ) :
    (u-4*a)*(v-4*e)+(u+4*a)*(v+4*e)-2*u*v = 32*a*e := by ring

theorem product_drift (z a : ℝ) :
    (z-4*a)*(z+4*a)-z^2 = -16*a^2 := by ring

theorem two_paths (h t a e p : ℝ) :
    32*(a^2+h-a*e)+8*(t-h)+p-16*a^2 =
    24*h+8*t+p+16*a^2-32*a*e := by ring

theorem chain_lower (h t p a e u v : ℝ)
    (hh : -2*u ≤ h) (ht : -2*v ≤ t) (hp : 1/32 ≤ p) :
    1/32-48*u-16*v-32*a*e ≤ 24*h+8*t+p+16*a^2-32*a*e := by nlinarith [sq_nonneg a]

end TectYM.PlaquetteTripleRate
