/-
# Stage 5 within-class discrimination: algebraic separation and symmetry

This module formalizes the focal four-nucleotide copying model with ordered
donor/recipient bias matrix `b_ar` (antisymmetric, bounded in magnitude by
1/2), calibrated S-over-W preference `delta`, and independent within-class
preferences `alpha = b_AT`, `gamma = b_GC`.

Formalized results:
* `class_copy_drift_independent`: the copying drift of the S-class frequency
  `p = x_G + x_C` is `2 U delta p (1-p)`, independent of `alpha` and `gamma`.
  Within-class bias terms cancel identically in the class sum.
* `total_copy_drift_zero`: antisymmetric copying conserves total frequency.
* `LQ_generator_decomposition`: the focal diversity `Q = 2(x_A x_T + x_G x_C)`
  generator separates mutation, sampling (`-Q/M`), cross-class W/S copying and
  the two within-class terms `alpha q_W (x_T-x_A)` and `gamma q_S (x_C-x_G)`.
* `Q_swapAT_invariant`, `Q_swapGC_invariant`: A<->T and G<->C permutations
  leave Q unchanged, giving the exact sign symmetries of the diversity law.
* `orientation_within_cancels`: averaging a bias table with its
  reverse-complement image cancels within-class entries (`b_AT`, `b_GC`) and
  preserves the W/S entry, so event-wise orientation averaging reduces to the
  Stage 4 W/S-only limit; persistent opposite-sign site preferences are not
  removed by this event-wise operation.

The generator identity assumes only the simplex normalization `sum x_i = 1`
and standard first-order diffusion generator algebra; it does not formalize
population simulation or claim sufficiency of the mechanism.
-/

import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp

namespace LewontinParadox.Stage5WithinClassBias

noncomputable section

/-- Four focal nucleotide frequencies A,T,G,C. -/
structure Freq where
  xA : ℝ
  xT : ℝ
  xG : ℝ
  xC : ℝ

/-- S-class (G+C) frequency. -/
def pS (x : Freq) : ℝ := x.xG + x.xC

/-- W-class (A+T) frequency. -/
def pW (x : Freq) : ℝ := x.xA + x.xT

/-- Class heterozygosity H = 2 p (1-p) in unconstrained form 2 pW pS. -/
def Hclass (x : Freq) : ℝ := 2 * pW x * pS x

/-- GC-conserving identity diversity Q = 2(x_A x_T + x_G x_C). -/
def Qco (x : Freq) : ℝ := 2 * (x.xA * x.xT + x.xG * x.xC)

/-- Ordered donor/recipient copying drift for A:
`2 U x_A (b_AT x_T + b_AG x_G + b_AC x_C)` with cross biases -delta. -/
def copyA (U alpha delta : ℝ) (x : Freq) : ℝ :=
  2 * U * x.xA * (alpha * x.xT - delta * (x.xG + x.xC))

def copyT (U alpha delta : ℝ) (x : Freq) : ℝ :=
  2 * U * x.xT * (-alpha * x.xA - delta * (x.xG + x.xC))

def copyG (U gamma delta : ℝ) (x : Freq) : ℝ :=
  2 * U * x.xG * (gamma * x.xC + delta * (x.xA + x.xT))

def copyC (U gamma delta : ℝ) (x : Freq) : ℝ :=
  2 * U * x.xC * (-gamma * x.xG + delta * (x.xA + x.xT))

/-- S-class copying drift is independent of within-class preferences `alpha`,
`gamma`; the within-class terms cancel identically in the class sum. -/
theorem class_copy_drift_independent (U _alpha gamma delta : ℝ) (x : Freq) :
    copyG U gamma delta x + copyC U gamma delta x
      = 2 * U * delta * pS x * pW x := by
  unfold copyG copyC pS pW
  ring

/-- W-class copying drift is the negative of the S-class drift. -/
theorem class_copy_drift_W (U alpha _gamma delta : ℝ) (x : Freq) :
    copyA U alpha delta x + copyT U alpha delta x
      = -(2 * U * delta * pS x * pW x) := by
  unfold copyA copyT pS pW
  ring

/-- Total antisymmetric copying drift sums to zero. -/
theorem total_copy_drift_zero (U alpha gamma delta : ℝ) (x : Freq) :
    copyA U alpha delta x + copyT U alpha delta x
      + copyG U gamma delta x + copyC U gamma delta x = 0 := by
  unfold copyA copyT copyG copyC
  ring

/-- Mutation drift for A under JC mutation with mass S. -/
def mutA (mu : ℝ) (x : Freq) : ℝ :=
  (mu / 3) * (x.xA + x.xT + x.xG + x.xC - 4 * x.xA)
def mutT (mu : ℝ) (x : Freq) : ℝ :=
  (mu / 3) * (x.xA + x.xT + x.xG + x.xC - 4 * x.xT)
def mutG (mu : ℝ) (x : Freq) : ℝ :=
  (mu / 3) * (x.xA + x.xT + x.xG + x.xC - 4 * x.xG)
def mutC (mu : ℝ) (x : Freq) : ℝ :=
  (mu / 3) * (x.xA + x.xT + x.xG + x.xC - 4 * x.xC)

/-- Direct generator application to Q by mutation + copying + WF sampling.
The covariance (`-Q/M`) is the standard second-order sampling term for
`Q = 2(x_A x_T + x_G x_C)`. -/
def LQdirect (mu U M alpha gamma delta : ℝ) (x : Freq) : ℝ :=
  (mutA mu x) * (2 * x.xT) + (mutT mu x) * (2 * x.xA)
  + (mutG mu x) * (2 * x.xC) + (mutC mu x) * (2 * x.xG)
  + (copyA U alpha delta x) * (2 * x.xT)
  + (copyT U alpha delta x) * (2 * x.xA)
  + (copyG U gamma delta x) * (2 * x.xC)
  + (copyC U gamma delta x) * (2 * x.xG)
  - (1 / M) * Qco x

/-- Separated LQ generator identity under the simplex normalization. -/
theorem LQ_generator_decomposition (mu U M alpha gamma delta : ℝ) (x : Freq)
    (hM : M ≠ 0)
    (hsum : x.xA + x.xT + x.xG + x.xC = 1) :
    LQdirect mu U M alpha gamma delta x
      = 2 * mu / 3 - (1 / M + 8 * mu / 3) * Qco x
        + 4 * U * (alpha * (x.xA * x.xT) * (x.xT - x.xA)
          + gamma * (x.xG * x.xC) * (x.xC - x.xG)
          + 2 * delta * (pW x * (x.xG * x.xC) - pS x * (x.xA * x.xT))) := by
  have hC : x.xC = 1 - x.xA - x.xT - x.xG := by linarith
  unfold LQdirect Qco mutA mutT mutG mutC
    copyA copyT copyG copyC pW pS
  rw [hC]
  field_simp [hM]
  ring

/-- A<->T permutation of frequencies. -/
def swapAT (x : Freq) : Freq := ⟨x.xT, x.xA, x.xG, x.xC⟩

/-- G<->C permutation of frequencies. -/
def swapGC (x : Freq) : Freq := ⟨x.xA, x.xT, x.xC, x.xG⟩

theorem Q_swapAT_invariant (x : Freq) : Qco (swapAT x) = Qco x := by
  unfold Qco swapAT; ring

theorem Q_swapGC_invariant (x : Freq) : Qco (swapGC x) = Qco x := by
  unfold Qco swapGC; ring

theorem Hclass_swapAT_invariant (x : Freq) : Hclass (swapAT x) = Hclass x := by
  unfold Hclass swapAT pW pS; ring

theorem Hclass_swapGC_invariant (x : Freq) : Hclass (swapGC x) = Hclass x := by
  unfold Hclass swapGC pW pS; ring

/-- Reverse-complement permutation P: A<->T and G<->C. -/
def revcomp (x : Freq) : Freq := swapGC (swapAT x)

theorem Q_revcomp_invariant (x : Freq) : Qco (revcomp x) = Qco x := by
  unfold revcomp; rw [Q_swapGC_invariant, Q_swapAT_invariant]

/-- Pairwise bias table for the four bases, explicitly indexed by donor and
recipient labels encoded as 0=A,1=T,2=G,3=C. -/
def biasEntry (alpha gamma delta : ℝ) (a r : Fin 4) : ℝ :=
  if a = 0 ∧ r = 1 then alpha
  else if a = 1 ∧ r = 0 then -alpha
  else if a = 2 ∧ r = 3 then gamma
  else if a = 3 ∧ r = 2 then -gamma
  else if (a = 2 ∨ a = 3) ∧ (r = 0 ∨ r = 1) then delta
  else if (a = 0 ∨ a = 1) ∧ (r = 2 ∨ r = 3) then -delta
  else 0

/-- Reverse-complement action on a bias table. -/
def complementBias (b : Fin 4 → Fin 4 → ℝ) : Fin 4 → Fin 4 → ℝ :=
  fun a r =>
    b (if a = 0 then 1 else if a = 1 then 0 else if a = 2 then 3 else 2)
      (if r = 0 then 1 else if r = 1 then 0 else if r = 2 then 3 else 2)

/-- Event-wise orientation average of a bias table with its reverse-complement
image. -/
def orientationAverage (b : Fin 4 → Fin 4 → ℝ) : Fin 4 → Fin 4 → ℝ :=
  fun a r => (b a r + complementBias b a r) / 2

/-- Within-class entries cancel exactly under reverse-complement averaging. -/
theorem orientation_within_cancels (alpha gamma delta : ℝ) :
    orientationAverage (biasEntry alpha gamma delta) 0 1 = 0
    ∧ orientationAverage (biasEntry alpha gamma delta) 1 0 = 0
    ∧ orientationAverage (biasEntry alpha gamma delta) 2 3 = 0
    ∧ orientationAverage (biasEntry alpha gamma delta) 3 2 = 0 := by
  simp [orientationAverage, complementBias, biasEntry]

end
end LewontinParadox.Stage5WithinClassBias
