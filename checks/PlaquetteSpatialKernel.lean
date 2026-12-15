import Mathlib

noncomputable section
namespace TectYM.PlaquetteSpatialKernel

/- Finite phase, norm and contrast checks. Spectral estimates are inputs. -/

theorem same_normal (x y d : ℤ) : (x+d)-(y+d) = x-y := by ring

theorem grid_alias (j k x m N : ℤ) :
    (j+k*N)*(x+m*N) - j*x = N*(j*m+k*x+k*m*N) := by ring

theorem phase_sum {α : Type} (s : Finset α) (z r : α → ℂ)
    (hz : ∀ i ∈ s, ‖z i‖ = 1) :
    ‖∑ i ∈ s, z i * r i‖ ≤ ∑ i ∈ s, ‖r i‖ := by
  refine (norm_sum_le _ _).trans ?_
  apply Finset.sum_le_sum
  intro i hi
  rw [norm_mul, hz i hi, one_mul]

theorem contrast_sum {α : Type} (s : Finset α) (a b r : α → ℝ)
    (d : ℝ) (h : ∀ i ∈ s, |a i| ≤ d * b i) :
    |∑ i ∈ s, a i * r i| ≤ d * ∑ i ∈ s, b i * |r i| := by
  rw [Finset.mul_sum]
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  apply Finset.sum_le_sum
  intro i hi
  rw [abs_mul, ← mul_assoc]
  exact mul_le_mul_of_nonneg_right (h i hi) (abs_nonneg _)

theorem contrast_floor (w L err v d : ℝ) (hd : 0 ≤ d)
    (he : err ≤ w * L / 2) (hv : (w * L - err) * d ≤ v) :
    w * L / 2 * d ≤ v := by
  exact le_trans (mul_le_mul_of_nonneg_right (by linarith) hd) hv

theorem image_scale (u D a b : ℝ) :
    -u/D * a - (u/D)^2 * b = -(u*a/D + u^2*b/D^2) := by ring

end TectYM.PlaquetteSpatialKernel
