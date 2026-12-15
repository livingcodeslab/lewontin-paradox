/-
! # Whole-tract choice versus independent per-mismatch resolution

A tract `T` covers a finite set of sites. At each site `j` let

    s_j = +1   if only homolog 1 carries S (G/C),
          −1   if only homolog 2 carries S,
           0   if both homologs have the same GC class.

`G_T = ∑_{j∈T} s_j` is the signed GC contrast of the two homologs over the
tract and `m_T = ∑_{j∈T} |s_j|` is the number of W/S mismatches in it.

## The whole-tract sign rule

Conditional on coverage, choose the first sequence with probability
`1/2 + δ_T·sgn(G_T)` (a fixed excess `δ_T ∈ [0, 1/2]` for this model), and
draw one winner shared across the tract. Then:

* `chooseProb_neg` — exchange symmetry: swapping the homologs sends the
  probability to its complement;
* `chooseProb_tie` — fair tie: `G_T = 0` gives `1/2`;
* `chooseProb_single` — one informative site (`|G_T| = m_T = 1`) gives
  `1/2 ± δ_T`;
* the three-base predictions (`ATT/GAC`, `AAT/GTC`, `ATC/GAT`) and the
  `ATG/GCT` check below.

## Whole-tract versus independent resolution

Relative to fair choice of the same two tracts, the whole-tract rule
increases the expected GC count by `δ_T·|G_T|` (`whole_tract_gain`), while
independent per-mismatch resolution toward S with probability `1/2 + δ_T`
increases it by `δ_T·m_T` (`independent_gain`). Always `|G_T| ≤ m_T`
(`abs_G_le_m`), with equality when no `+1` and `−1` both occur
(`abs_G_eq_m_of_noneg`, `abs_G_eq_m_of_nonpos`). One S gain on each homolog
gives `G_T = 0`, `m_T = 2`: the whole-tract gain is zero and the independent
gain is `2δ_T`. With multiple opposing mismatches the two rules may have
different S marginals: the whole-tract rule depends only on the sign of the
sum, the independent rule on the number of W/S sites.

For a fixed tract excess `δ_T` and `E[m_T] > 0`, pooling counts gives

    δ_pooled = δ_T·E[|G_T|] / E[m_T]

(`delta_pooled`), with the numerator and denominator over the same event
measure. With varying excess the numerator becomes `E[δ_T·|G_T|]`. This
identity concerns expected GC gain; relating it to an observed fraction of
converted SNPs requires a matched observation model, and a variant-level
conversion estimate may already average over cancellation and ascertainment
(do not apply the adjustment twice).

The raw linear-response identity `E[G_T²]/E[m_T] = 1 + R̄` is a separate
second-moment statement over covered W/S opportunities; it is not proved
here and must use the raw statistic `s_i·∑_{j≠i}s_j·K(|x_i − x_j|)` within
a callable run, not the observed-minus-permuted excess reported in the
paper.
-/

import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

namespace LewontinParadox.TractChoice

variable {ι : Type*} [Fintype ι]

/-- Signed contrast `G_T = ∑ s_j`. -/
noncomputable def G (s : ι → ℝ) : ℝ := ∑ i, s i

/-- Number of W/S mismatches `m_T = ∑ |s_j|`. -/
noncomputable def mism (s : ι → ℝ) : ℝ := ∑ i, |s i|

/-- Sign of a real number: `1` if positive, `−1` if negative, `0` if zero. -/
noncomputable def sgn (x : ℝ) : ℝ :=
  if 0 < x then 1 else if x < 0 then -1 else 0

/-- Probability of choosing the first homolog under the whole-tract sign
rule: `1/2 + δ·sgn(G_T)`. -/
noncomputable def chooseProb (δ : ℝ) (s : ι → ℝ) : ℝ :=
  1 / 2 + δ * sgn (G s)

theorem sgn_neg (x : ℝ) : sgn (-x) = -sgn x := by
  unfold sgn
  by_cases h1 : 0 < x
  · have h2 : ¬ (0 < -x) := by linarith
    have h3 : -x < 0 := by linarith
    rw [if_neg h2, if_pos h3, if_pos h1]
  · have hx : x ≤ 0 := le_of_not_gt h1
    by_cases h2 : x < 0
    · have h3 : 0 < -x := by linarith
      rw [if_pos h3, if_neg h1, if_pos h2]
      norm_num
    · have hx0 : x = 0 := le_antisymm hx (le_of_not_gt h2)
      subst hx0
      simp

theorem sgn_mul_self (x : ℝ) : sgn x * x = |x| := by
  unfold sgn
  by_cases h1 : 0 < x
  · rw [if_pos h1, abs_of_pos h1]; ring
  · by_cases h2 : x < 0
    · rw [if_neg h1, if_pos h2, abs_of_neg h2]; ring
    · have hx : x = 0 := by linarith
      rw [if_neg h1, if_neg h2, hx]; simp

/-- Exchange symmetry: swapping the two homologs (`s ↦ −s`) sends the
whole-tract choice probability to its complement. -/
theorem chooseProb_neg (δ : ℝ) (s : ι → ℝ) :
    chooseProb δ (fun i => -s i) = 1 - chooseProb δ s := by
  unfold chooseProb G
  simp only [Finset.sum_neg_distrib]
  rw [sgn_neg]
  ring

/-- Fair tie: a tract with `G_T = 0` transmits the first homolog with
probability `1/2`. -/
theorem chooseProb_tie (δ : ℝ) (s : ι → ℝ) (h : G s = 0) :
    chooseProb δ s = 1 / 2 := by
  unfold chooseProb sgn
  rw [h]
  norm_num

/-- One informative site: if exactly one site is a W/S mismatch and it lies
on homolog 1 (`s = 1` on a singleton), `chooseProb = 1/2 + δ`. -/
theorem chooseProb_single_plus (δ : ℝ) :
    chooseProb δ (fun i : Fin 1 => (1 : ℝ)) = 1 / 2 + δ := by
  unfold chooseProb G sgn
  simp

theorem chooseProb_single_minus (δ : ℝ) :
    chooseProb δ (fun i : Fin 1 => (-1 : ℝ)) = 1 / 2 - δ := by
  have hG : G (fun i : Fin 1 => (-1 : ℝ)) = -1 := by
    unfold G; simp [Fin.sum_univ_one]
  unfold chooseProb
  rw [hG]
  unfold sgn
  rw [if_neg (by norm_num : ¬ (0 : ℝ) < -1), if_pos (by norm_num : (-1 : ℝ) < 0)]
  ring

/-! ## The three-base diploids of Fig. 2C and the ATG/GCT check -/

/-- `ATT/GAC`: `s = (−1, 0, −1)`; the central `A` is on homolog 2. -/
noncomputable def sATT : Fin 3 → ℝ
  | 0 => -1
  | 1 => 0
  | 2 => -1

/-- `AAT/GTC`: `s = (−1, 0, −1)`; the central `A` is on homolog 1. -/
noncomputable def sAAT : Fin 3 → ℝ
  | 0 => -1
  | 1 => 0
  | 2 => -1

/-- `ATC/GAT`: `s = (−1, 0, 1)`. -/
noncomputable def sATC : Fin 3 → ℝ
  | 0 => -1
  | 1 => 0
  | 2 => 1

/-- `ATG/GCT`: `s = (−1, −1, 1)`. -/
noncomputable def sATG : Fin 3 → ℝ
  | 0 => -1
  | 1 => -1
  | 2 => 1

theorem G_sATT : G sATT = -2 := by
  unfold G sATT; simp [Fin.sum_univ_three]; norm_num

theorem G_sATC : G sATC = 0 := by
  unfold G sATC; simp [Fin.sum_univ_three]

theorem G_sATG : G sATG = -1 := by
  unfold G sATG; simp [Fin.sum_univ_three]

/-- `ATT/GAC`: probability that the central `A` (on homolog 2) is
transmitted is `1/2 + δ_T`. -/
theorem central_A_ATT (δ : ℝ) :
    1 - chooseProb δ sATT = 1 / 2 + δ := by
  rw [show chooseProb δ sATT = 1 / 2 - δ from ?_]
  · ring
  unfold chooseProb
  rw [G_sATT]
  unfold sgn
  norm_num
  ring

/-- `AAT/GTC`: probability that the central `A` (on homolog 1) is
transmitted is `1/2 − δ_T`. -/
theorem central_A_AAT (δ : ℝ) :
    chooseProb δ sAAT = 1 / 2 - δ := by
  unfold chooseProb
  have h : G sAAT = -2 := by unfold G sAAT; simp [Fin.sum_univ_three]; norm_num
  rw [h]
  unfold sgn
  norm_num
  ring

/-- `ATC/GAT`: probability that the central `A` is transmitted is `1/2`. -/
theorem central_A_ATC (δ : ℝ) :
    1 - chooseProb δ sATC = 1 / 2 := by
  have h : chooseProb δ sATC = 1 / 2 := by
    unfold chooseProb sgn
    rw [G_sATC]
    norm_num
  rw [h]
  ring

/-- `ATG/GCT`: the whole-tract rule favors the `GCT` haplotype with
probability `1/2 + δ_T` (so it favors `T` over `G` at the third site). -/
theorem GCT_favored (δ : ℝ) :
    1 - chooseProb δ sATG = 1 / 2 + δ := by
  have h : chooseProb δ sATG = 1 / 2 - δ := by
    unfold chooseProb sgn
    rw [G_sATG]
    norm_num
    ring
  rw [h]
  ring

/-! ## GC gain: whole-tract versus independent resolution -/

/-- **Whole-tract GC gain.** If homolog 1 has `S1` strong bases and homolog 2
has `S2` (`S1 − S2 = G_T`), the whole-tract rule increases the expected GC
count over fair choice by `δ_T·|G_T|`. -/
theorem whole_tract_gain (δ S1 S2 : ℝ) (h : S1 - S2 = G (fun _ : Fin 1 => S1 - S2)) :
    (1 / 2 + δ * sgn (S1 - S2)) * S1
        + (1 - (1 / 2 + δ * sgn (S1 - S2))) * S2 - (S1 + S2) / 2
      = δ * |S1 - S2| := by
  have h1 : (1 / 2 + δ * sgn (S1 - S2)) * S1
        + (1 - (1 / 2 + δ * sgn (S1 - S2))) * S2 - (S1 + S2) / 2
      = δ * (sgn (S1 - S2) * (S1 - S2)) := by ring
  rw [h1, sgn_mul_self]

/-- **Independent per-mismatch GC gain.** Resolving each of the `m_T` W/S
mismatches independently toward S with probability `1/2 + δ_T` increases the
expected GC count over fair resolution by `δ_T·m_T`. -/
theorem independent_gain (δ m : ℝ) :
    (1 / 2 + δ) * m - (1 / 2) * m = δ * m := by ring

/-- **Triangle inequality:** `|G_T| ≤ m_T`. -/
theorem abs_G_le_m (s : ι → ℝ) : |G s| ≤ mism s := by
  unfold G mism
  exact Finset.abs_sum_le_sum_abs _ _

/-- Equality holds when all nonzero signs are the same (all `s_i ≥ 0`). -/
theorem abs_G_eq_m_of_noneg (s : ι → ℝ) (h : ∀ i, 0 ≤ s i) :
    |G s| = mism s := by
  unfold G mism
  rw [abs_of_nonneg (Finset.sum_nonneg (fun i _ => h i))]
  exact Finset.sum_congr rfl (fun i _ => (abs_of_nonneg (h i)).symm)

/-- Equality holds when all nonzero signs are the same (all `s_i ≤ 0`). -/
theorem abs_G_eq_m_of_nonpos (s : ι → ℝ) (h : ∀ i, s i ≤ 0) :
    |G s| = mism s := by
  unfold G mism
  rw [abs_of_nonpos (Finset.sum_nonpos (fun i _ => h i))]
  rw [← Finset.sum_neg_distrib]
  exact Finset.sum_congr rfl (fun i _ => (abs_of_nonpos (h i)).symm)

/-- One `S` gain on each homolog: `G_T = 0`, `m_T = 2`, so the whole-tract
gain is `0` and the independent gain is `2δ_T`. -/
theorem one_each_gain (δ : ℝ) :
    G (fun i : Fin 2 => if i = 0 then (1 : ℝ) else -1) = 0
      ∧ mism (fun i : Fin 2 => if i = 0 then (1 : ℝ) else -1) = 2
      ∧ (1 / 2 + δ * sgn (G (fun i : Fin 2 => if i = 0 then (1 : ℝ) else -1)))
            * 1 + (1 - (1 / 2 + δ * sgn (G (fun i : Fin 2 => if i = 0 then (1 : ℝ) else -1))))
            * 1 - (1 + 1) / 2 = δ * |G (fun i : Fin 2 => if i = 0 then (1 : ℝ) else -1)|
      ∧ ((1 / 2 + δ) * 2 - (1 / 2) * 2 = δ * 2) := by
  have hG : G (fun i : Fin 2 => if i = 0 then (1 : ℝ) else -1) = 0 := by
    unfold G; simp [Fin.sum_univ_two]
  have hm : mism (fun i : Fin 2 => if i = 0 then (1 : ℝ) else -1) = 2 := by
    unfold mism; simp [Fin.sum_univ_two]; norm_num
  refine ⟨hG, hm, ?_, independent_gain δ 2⟩
  rw [hG]
  norm_num

/-! ## Pooled excess -/

/-- **Pooled excess.** With constant `δ_T` and event weights `w`,
`E[δ_T·|G_T|]/E[m_T] = δ_T·E[|G_T|]/E[m_T]`. -/
theorem delta_pooled {Ω : Type*} [Fintype Ω] (w : Ω → ℝ) (Gv mv : Ω → ℝ)
    (δ : ℝ) (hm : ∑ ω, w ω * mv ω ≠ 0) :
    (∑ ω, w ω * (δ * |Gv ω|)) / (∑ ω, w ω * mv ω)
      = δ * ((∑ ω, w ω * |Gv ω|) / (∑ ω, w ω * mv ω)) := by
  have hL : ∑ ω, w ω * (δ * |Gv ω|) = δ * ∑ ω, w ω * |Gv ω| := by
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl (fun ω _ => by ring)
  rw [hL]
  field_simp [hm]

end LewontinParadox.TractChoice
