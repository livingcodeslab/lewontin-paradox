/-
# Stage 2: fixed-site mixture algebra

Formalized algebraic core for the focal-copying / noncopying-background
mixture feasibility analysis:

* `composition_fraction_le`: with nonnegative background class frequency
  `p_bg ≥ 0`, a copying fraction `f ≤ 1`, and observed aggregate composition
  `≤ GC_high`, the copying fraction is bounded above by `GC_high / p_c`.
* `diversity_fraction_ge`: if the copying site has lower diversity than the
  background (`T_c < T_bg`) and the aggregate diversity is below `T_cap`, the
  copying fraction is bounded below by `(T_bg - T_cap)/(T_bg - T_c)`.
* `mixture_incompatible`: when that diversity-required lower bound exceeds
  the composition-permitted upper bound, no fixed-site mixture fraction can
  satisfy both constraints simultaneously.
* `aggregateBeta_le_iff` and `aggregateBeta_ge_neg_iff`: the aggregate
  log-census slope is a `T`-weighted average of component slopes; imposing
  `|β| ≤ 0.1` is equivalent to linear inequalities on the weighted numerator.

Scope: exact real algebra and inequalities for fixed-site weights; the
finite-population numerical envelopes and empirical denominator audit are not
formalized here.
-/
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

namespace LewontinParadox.BiologicalPlateauStage2

noncomputable section

/-- Aggregate class/GC composition of a fixed-site mixture. -/
def aggregateComposition (p_c p_bg f : ℝ) : ℝ :=
  f * p_c + (1 - f) * p_bg

/-- Aggregate total diversity of a fixed-site mixture. -/
def aggregateDiversity (T_c T_bg f : ℝ) : ℝ :=
  f * T_c + (1 - f) * T_bg

/-- Aggregate log-census slope as the T-weighted component average. -/
def aggregateBeta (T_c T_bg beta_c beta_bg f : ℝ) : ℝ :=
  (f * T_c * beta_c + (1 - f) * T_bg * beta_bg) /
    (f * T_c + (1 - f) * T_bg)

/-- Composition upper bound on the copying fraction when `p_bg ≥ 0` and `f ≤ 1`. -/
theorem composition_fraction_le (p_c p_bg g_hi f : ℝ)
    (hpc : 0 < p_c) (hpb : 0 ≤ p_bg) (hf1 : f ≤ 1)
    (hcomp : aggregateComposition p_c p_bg f ≤ g_hi) :
    f ≤ g_hi / p_c := by
  unfold aggregateComposition at hcomp
  have hnonneg : 0 ≤ (1 - f) * p_bg := mul_nonneg (by linarith) hpb
  have hle : f * p_c ≤ g_hi := by linarith
  rw [le_div_iff₀ hpc]
  exact hle

/-- Diversity lower bound on the copying fraction when `T_c < T_bg`. -/
theorem diversity_fraction_ge (T_c T_bg T_cap f : ℝ)
    (hTc : T_c < T_bg) (hcap : T_cap < T_bg)
    (hdivers : aggregateDiversity T_c T_bg f ≤ T_cap) :
    (T_bg - T_cap) / (T_bg - T_c) ≤ f := by
  unfold aggregateDiversity at hdivers
  have hden : 0 < T_bg - T_c := by linarith
  have hden2 : 0 < T_bg - T_cap := by linarith
  rw [div_le_iff₀ hden]
  nlinarith

/-- No fixed-site mixture fraction simultaneously satisfies composition and
diversity caps when the diversity-required fraction exceeds the maximum
composition-permitted fraction. -/
theorem mixture_incompatible (p_c p_bg g_hi T_c T_bg T_cap f : ℝ)
    (hpc : 0 < p_c) (hpb : 0 ≤ p_bg) (hf1 : f ≤ 1)
    (hTc : T_c < T_bg) (hcap : T_cap < T_bg)
    (hcomp : aggregateComposition p_c p_bg f ≤ g_hi)
    (hdivers : aggregateDiversity T_c T_bg f ≤ T_cap)
    (hgap : g_hi / p_c < (T_bg - T_cap) / (T_bg - T_c)) : False := by
  have hle := composition_fraction_le p_c p_bg g_hi f hpc hpb hf1 hcomp
  have hge := diversity_fraction_ge T_c T_bg T_cap f hTc hcap hdivers
  linarith

/-- With zero background GC and composition in `[g_lo, g_hi]`, the copying
fraction is bounded to `[g_lo/p_c, g_hi/p_c]`. -/
theorem composition_pbg_zero_bounds (p_c g_lo g_hi f : ℝ)
    (hpc : 0 < p_c)
    (hlo : g_lo ≤ f * p_c) (hhi : f * p_c ≤ g_hi) :
    g_lo / p_c ≤ f ∧ f ≤ g_hi / p_c := by
  constructor
  · rw [div_le_iff₀ hpc]
    exact hlo
  · rw [le_div_iff₀ hpc]
    exact hhi

/-- The aggregate slope is a T-weighted average; `β ≤ cap` is equivalent to
the corresponding linear inequality when total diversity is positive. -/
theorem aggregateBeta_le_iff (T_c T_bg beta_c beta_bg f cap : ℝ)
    (hden : 0 < f * T_c + (1 - f) * T_bg) :
    aggregateBeta T_c T_bg beta_c beta_bg f ≤ cap ↔
      f * T_c * beta_c + (1 - f) * T_bg * beta_bg ≤
        cap * (f * T_c + (1 - f) * T_bg) := by
  unfold aggregateBeta
  rw [div_le_iff₀ hden]

/-- The lower slope bound `-cap ≤ β` is equivalent to the corresponding
linear inequality when total diversity is positive. -/
theorem aggregateBeta_ge_neg_iff (T_c T_bg beta_c beta_bg f cap : ℝ)
    (hden : 0 < f * T_c + (1 - f) * T_bg) :
    (-cap) ≤ aggregateBeta T_c T_bg beta_c beta_bg f ↔
      (-cap) * (f * T_c + (1 - f) * T_bg) ≤
        f * T_c * beta_c + (1 - f) * T_bg * beta_bg := by
  unfold aggregateBeta
  rw [le_div_iff₀ hden]

end

end LewontinParadox.BiologicalPlateauStage2
