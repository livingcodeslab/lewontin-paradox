/-
! # The tract kernel `K(d)`

A tract of length `L` has a translation-invariant start on a line. Given a
focal site, the start positions that make the tract cover the site number
`L`; the positions that make it cover both the focal site and a point at
distance `d ≥ 0` number `(L − d)_+`. Summing over a finite distribution of
tract lengths with event probabilities `m_i` gives

    K(d) = E[(L − d)_+] / E[L].

`K(0) = 1`, `0 ≤ K(d) ≤ 1` and `K` is nonincreasing (`kernel_zero`,
`kernel_nonneg`, `kernel_le_one`, `kernel_antitone`); the weights of the
tracts that cover the focal site are proportional to event probability
times length (`K_eq_coverWeight_average`). For opposite flanks at distances
`dL, dR` a single contiguous tract reaches both exactly when it spans
`dL + dR`: `q_both = K(dL + dR)` and
`q_any = K(dL) + K(dR) − K(dL + dR)` (`qBoth`, `qAny`, `qAny_add_qBoth`).
With only one flank present, the reach probability is simply `K(d)`.

These are geometric co-coverage probabilities under a homogeneous
start model. They do not include the probability that a conversion event
occurs, the probability that the richer haplotype wins, or boundary and
callable-run effects (a contig boundary or a finite callable run truncates
the number of admissible starts). Conditioning on a tract being retained
(e.g. by an assay) can change the length weights; `K` keeps the geometry
separate from those likelihoods.
-/

import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum.Basic
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Algebra.BigOperators.Field
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

namespace LewontinParadox.TractKernel

variable {ι : Type*} [Fintype ι]

/-- Expected tract length `E[L] = ∑ᵢ mᵢ·Lᵢ`. -/
noncomputable def meanLength (L m : ι → ℝ) : ℝ :=
  ∑ i, m i * L i

/-- Expected truncated excess `E[(L − d)_+]` for `d ≥ 0` (natural
subtraction is already truncated at zero). -/
noncomputable def excess (L m : ι → ℝ) (d : ℝ) : ℝ :=
  ∑ i, m i * max (L i - d) 0

/-- Tract reach probability `K(d) = E[(L − d)_+]/E[L]`. -/
noncomputable def K (L m : ι → ℝ) (d : ℝ) : ℝ :=
  excess L m d / meanLength L m

/-- `K(0) = 1` when `E[L] ≠ 0` and lengths are nonnegative. -/
theorem kernel_zero (L m : ι → ℝ) (hL : ∀ i, 0 ≤ L i) (hmean : meanLength L m ≠ 0) :
    K L m 0 = 1 := by
  have hex : excess L m 0 = meanLength L m := by
    unfold excess meanLength
    refine Finset.sum_congr rfl (fun i _ => ?_)
    rw [max_eq_left (by linarith [hL i])]
    ring
  unfold K
  rw [hex, div_self hmean]

/-- `K(d) ≥ 0` for `d ≥ 0` and nonnegative weights and lengths. -/
theorem kernel_nonneg (L m : ι → ℝ) (d : ℝ) (hd : 0 ≤ d)
    (hm : ∀ i, 0 ≤ m i) (hmean : 0 < meanLength L m) :
    0 ≤ K L m d := by
  unfold K
  refine div_nonneg ?_ (le_of_lt hmean)
  unfold excess
  exact Finset.sum_nonneg (fun i _ => mul_nonneg (hm i) (le_max_right _ _))

/-- `K(d) ≤ 1` for `d ≥ 0` and nonnegative weights and lengths. -/
theorem kernel_le_one (L m : ι → ℝ) (d : ℝ) (hd : 0 ≤ d)
    (hm : ∀ i, 0 ≤ m i) (hL : ∀ i, 0 ≤ L i) (hmean : 0 < meanLength L m) :
    K L m d ≤ 1 := by
  unfold K
  rw [div_le_one hmean]
  unfold excess meanLength
  refine Finset.sum_le_sum (fun i _ => ?_)
  refine mul_le_mul_of_nonneg_left ?_ (hm i)
  have h1 : L i - d ≤ L i := by linarith
  exact max_le h1 (hL i)

/-- `K` is nonincreasing in the distance `d`. -/
theorem kernel_antitone (L m : ι → ℝ) (d₁ d₂ : ℝ) (hd : d₁ ≤ d₂)
    (hm : ∀ i, 0 ≤ m i) (hmean : 0 < meanLength L m) :
    K L m d₂ ≤ K L m d₁ := by
  unfold K
  refine div_le_div_of_nonneg_right ?_ (le_of_lt hmean)
  unfold excess
  refine Finset.sum_le_sum (fun i _ => ?_)
  refine mul_le_mul_of_nonneg_left ?_ (hm i)
  exact max_le_max_right 0 (by linarith)

/-- The weights of the tracts that cover the focal site are proportional to
event probability times length: `K(d) = ∑ᵢ wᵢ·((Lᵢ − d)_+/Lᵢ)` with
`wᵢ = mᵢ·Lᵢ / E[L]`. -/
theorem K_eq_coverWeight_average (L m : ι → ℝ) (d : ℝ)
    (hL : ∀ i, L i ≠ 0) (hmean : meanLength L m ≠ 0) :
    K L m d = ∑ i, (m i * L i / meanLength L m) * (max (L i - d) 0 / L i) := by
  unfold K excess
  rw [Finset.sum_div]
  refine Finset.sum_congr rfl (fun i _ => ?_)
  field_simp [hL i, hmean]

/-! ## Opposite flanks, one flank, and exact fixtures -/

/-- A single contiguous tract reaches both opposite flanks when it spans
their separation `dL + dR`: `q_both = K(dL + dR)`. -/
noncomputable def qBoth (L m : ι → ℝ) (dL dR : ℝ) : ℝ :=
  K L m (dL + dR)

/-- A tract reaches at least one of two opposite flanks:
`q_any = K(dL) + K(dR) − K(dL + dR)`. -/
noncomputable def qAny (L m : ι → ℝ) (dL dR : ℝ) : ℝ :=
  K L m dL + K L m dR - K L m (dL + dR)

theorem qAny_add_qBoth (L m : ι → ℝ) (dL dR : ℝ) :
    qAny L m dL dR + qBoth L m dL dR = K L m dL + K L m dR := by
  unfold qAny qBoth
  ring

theorem qAny_eq (L m : ι → ℝ) (dL dR : ℝ) :
    qAny L m dL dR = K L m dL + K L m dR - K L m (dL + dR) := rfl

/-- With only one flank at distance `d`, the reach probability is `K(d)`. -/
theorem qAny_one_flank (L m : ι → ℝ) (d : ℝ) :
    qAny L m d 0 + qBoth L m d 0 = K L m d + K L m 0 :=
  qAny_add_qBoth L m d 0

/-- Deterministic tract length `ℓ`: `K(d) = (ℓ − d)_+/ℓ`. -/
theorem K_deterministic (ℓ : ℝ) (ℓpos : 0 < ℓ) (d : ℝ) :
    K (fun _ : Fin 1 => ℓ) (fun _ : Fin 1 => (1 : ℝ)) d
      = max (ℓ - d) 0 / ℓ := by
  unfold K excess meanLength
  simp [Fin.sum_univ_one]

/-- Equal event masses at lengths 1 and 3 give `K(1) = 1/2`. -/
theorem K_mixture_1_3 :
    K (fun i : Fin 2 => if i = 0 then (1 : ℝ) else 3)
      (fun _ : Fin 2 => (1 / 2 : ℝ)) 1 = 1 / 2 := by
  unfold K excess meanLength
  simp [Fin.sum_univ_two]
  norm_num

end LewontinParadox.TractKernel
