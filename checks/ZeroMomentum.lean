import Mathlib

noncomputable section
namespace TectYM.ZeroMomentum

/- Implications for real scalars. Spatial covariance, conditional independence
and the Gaussian realization must be established for the specific path. -/

theorem packing (size total d var : ℝ)
    (ht : 0 < total) (hp : total ≤ 5*size)
    (h : size * d^2 / 2 ≤ total * var) :
    d^2 / 10 ≤ var := by
  apply le_of_mul_le_mul_left _ ht
  nlinarith only [h, mul_nonneg (sub_nonneg.mpr hp) (sq_nonneg d)]

theorem two_staples (w d v : ℝ) (hd : 0 ≤ d)
    (hw : 2*d ≤ w) (h : d*w/4 ≤ v) : d^2/2 ≤ v := by
  nlinarith [mul_le_mul_of_nonneg_left hw hd]

theorem noise_sum (n k s : ℝ) (hn : 0 < n) (h : s ≤ 5*n*k) :
    s / n ≤ 5*k := by
  apply (div_le_iff₀ hn).mpr
  nlinarith

theorem witness (v l D m : ℝ) (hl : 0 < l) (hd : 0 ≤ D) (hv : l ≤ v)
    (hw : v^2 ≤ m*(v+D)) : l/(l+D)*v ≤ m := by
  have hp : 0 < v := lt_of_lt_of_le hl hv
  rw [div_mul_eq_mul_div]
  apply (div_le_iff₀ (by positivity : 0 < l + D)).mpr
  apply le_of_mul_le_mul_right _ (show 0 < v+D by positivity)
  have a := mul_le_mul_of_nonneg_right hw (show 0 ≤ l+D by positivity)
  have b := mul_nonneg (mul_nonneg hp.le hd) (sub_nonneg.mpr hv)
  nlinarith only [a,b]

theorem window (p v l R m w : ℝ) (hp : 0 < p) (hr : p ≤ R) (hv : l ≤ v)
    (hm : p*v ≤ m) (hw : m ≤ p/2*(v-w) + R*w) :
    l*p/(2*R-p) ≤ w := by
  apply (div_le_iff₀ (by linarith : 0 < 2*R-p)).mpr
  nlinarith [mul_le_mul_of_nonneg_left hv hp.le]

theorem time_floor (v l p b y : ℝ) (n : ℕ)
    (hl : 0 ≤ l) (hv : l ≤ v) (hp : 0 ≤ p) (hb : p ≤ b)
    (hj : v*b^n ≤ y) : l*p^n ≤ y := by
  exact le_trans (mul_le_mul hv (pow_le_pow_left₀ hp hb n)
    (pow_nonneg hp n) (le_trans hl hv)) hj

end TectYM.ZeroMomentum
