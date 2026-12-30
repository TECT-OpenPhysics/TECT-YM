import Mathlib

namespace PlaquetteOptimumAudit

theorem cubic (x y z q v : ℝ) :
    (v+q*x)*(v+q*y)*(v+q*z)
      - x*(v+q*y)*(v+q*z) - y*(v+q*x)*(v+q*z) - z*(v+q*x)*(v+q*y)
    = v^3+(q-1)*(x+y+z)*v^2+q*(q-2)*(x*y+x*z+y*z)*v+q^2*(q-3)*x*y*z := by
  ring

theorem edgeLow (q k : ℝ) :
    let d := 2-(q-1)*k
    let z := 2+k-q
    let v := z-q+1
    d*v^2+2*(q-1)*(d+k*z)*v-4*q*(2-q)*k*z =
      (1-k)*((3/2-q)*(k^2+3*k+4)+k*(1-k)/2) := by
  dsimp
  ring

theorem edgeHigh (q k : ℝ) :
    let d := 2-(q-1)*k
    let z := 2+k-q
    let t := q-3/2
    d*(2*z/3)^2+2*(q-1)*(d+k*z)*(2*z/3)-4*q*(2-q)*k*z =
      4*z/9*(4*k*t^2+2*(k+1)*(k+2)*t+(4-k)*(1-k)) := by
  dsimp
  ring

theorem margin (q k z d : ℝ) (hd : d = 2-(q-1)*k)
    (hz : z = 2+k-q) :
    1-(1-q/2+q*(k+z/d)/4+z*(1-k)/16) =
    (1-k)*(q/4-z/16)+q*(1-z/d)/4 := by
  rw [hd, hz]
  ring

theorem slack (l m a b z h r : ℝ) (hz : 0 ≤ z)
    (ha : z*(r-a) ≤ l) (hb : z*(r-b) ≤ m)
    (hh : 1-h ≤ r-a+(r-b)) (ho : m ≤ l) : z*(1-h) ≤ 2*l := by
  linarith [mul_le_mul_of_nonneg_left hh hz]

theorem factor (a b n : ℝ) :
    1-(a+b-a*b*n) = 1-a-b*(1-a*n) := by ring

theorem difference (a b u q z p : ℝ) :
    z*(q*a+(1-a)*u)-z+q*((1-a)*u-1)-z*b*p =
    (z*(q-1)-q)*a-(q+z)*(1-a)*(1-u)-z*b*p := by ring

theorem product (x y w : ℝ) :
    w*x*y-1 = (w-1)+w*(x-1)*y+w*(y-1) := by ring

theorem strong (x c s w : ℝ) (hx : x ≤ 3*c)
    (hc : 0 ≤ c) (h : 0 ≤ s) (hs : s ≤ 1) (hw : s ≤ w) :
    s*(1+x/48) ≤ w+c/16 := by
  nlinarith [mul_le_mul_of_nonneg_left hx h, mul_le_mul_of_nonneg_right hs hc]

theorem switch (r : ℝ) :
    23-12*r^2-27*r^4 = (73-(9*r^2+2)^2)/3 := by ring

end PlaquetteOptimumAudit
