import Mathlib

namespace PlaquetteNormalization

theorem endpoint (q k : ℝ) :
    let d := 2+k-q*k
    let z := 2+k-q
    let v := (z-q+1)/2
    4*(d*v^2+(q-1)*(d+k*z)*v-q*(2-q)*k*z) =
      (1-k)*((3/2-q)*(k^2+3*k+4)+k*(1-k)/2) := by
  dsimp
  ring

theorem lastLoss (z l a b m y w : ℝ)
    (h : z*m*y*w ≤ z*(2*l-1)) :
    z*(1-(a+b-m*y*w)) ≤ z*(l-a)+z*(l-b) := by
  linarith

theorem pointwise (s t m y z e : ℝ) (hs : m ≤ s)
    (ht : m*(1+e)^2 ≤ t) (hy : 0 ≤ (1+e*y)*(1+e*z)) :
    m*((1+e*y)*(1+e*z)) ≤ s*((1+e*y)*(1+e*z)) ∧
      m*(1+e*y)*(1+e*z)*(1+e)^2 ≤ t*((1+e*y)*(1+e*z)) := by
  constructor
  · exact mul_le_mul_of_nonneg_right hs hy
  · rw [show m*(1+e*y)*(1+e*z)*(1+e)^2 = m*(1+e)^2*((1+e*y)*(1+e*z)) by ring]
    exact mul_le_mul_of_nonneg_right ht hy

theorem seamFactor (e y : ℝ) (he : -(1/16) ≤ e) (h : 0 ≤ y) (hy : y ≤ 1) :
    y*(1+e*y) ≤ 1+e := by
  have h2 : 0 ≤ e+1/16 := by linarith
  have h3 : 0 ≤ 1+y := by linarith
  have h1 : 0 ≤ 1+e*(1+y) := by nlinarith [mul_nonneg h2 h3]
  nlinarith [mul_nonneg (sub_nonneg.mpr hy) h1]

theorem chordSlope (q : ℝ) :
    let h := 8*q*(3-q)/27
    (2*q*(3-q)/27)*(12-5*q)/3 - q*h/4 = h*(1-2*q/3) ∧
      4*q^2*(3-q)/81 = h*q/6 := by
  dsimp
  constructor <;> ring

theorem transverseOrder (e f y : ℝ) (hef : e ≤ f) (hy : y ≤ 1) :
    (1+f*y)*(1+e) ≤ (1+e*y)*(1+f) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hef) (sub_nonneg.mpr hy)]

theorem contact (u W : ℝ) :
    W*16*(1+3*u)-108*(1-u)*(1+u) =
      4*(27*(u^2-1)+4*W*(1+3*u)) := by ring

theorem sameLeading (s a b c x : ℝ) :
    (1+c*x)^2*(s+a*x)-(s+b*x) =
      x*(a-b+2*c*s)+x^2*(c^2*s+2*c*a+c^2*a*x) := by ring

theorem otherCompetitor (h d x : ℝ)
    (hd : d < h*x/3) : h+d < h*(1+x/3) := by
  linarith

theorem missingCosines (q a : ℝ) (hq : 1 < q) (ha : 0 ≤ a) (ha' : a ≤ 1) :
    let y := a*((2-(2-q)*a)/(1+(q-1)*a))
    y/2 ≤ a ∧ a ≤ y := by
  have hd : 0 < 1+(q-1)*a := by nlinarith
  have lo : 1 ≤ (2-(2-q)*a)/(1+(q-1)*a) := by
    rw [le_div_iff₀ hd]
    linarith
  have hi : (2-(2-q)*a)/(1+(q-1)*a) ≤ 2 := by
    rw [div_le_iff₀ hd]
    nlinarith
  dsimp
  constructor
  · linarith [mul_le_mul_of_nonneg_left hi ha]
  · linarith [mul_le_mul_of_nonneg_left lo ha]

end PlaquetteNormalization
