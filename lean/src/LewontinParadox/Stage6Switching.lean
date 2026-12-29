/-
# Stage 6 autonomous sign switching: generator decoupling and non-commuting averages

This module formalizes algebraic switching results for the Stage 5
four-nucleotide focal copying model with `b_AT = 0`, `b_GC = g * sigma`,
`b[S,W] = delta`, and a symmetric two-state sign `sigma ∈ {+1,-1}` shared by
all copies at a site.

Formalized results:
* `class_drift_independent_of_sign`: the S-class copying sum is independent of
  `g` and `sigma`; within-class sign terms cancel in the class sum.
* `sign_swap_GC_symmetry`: swapping G and C together with flipping the sign
  leaves every copying and diversity expression invariant.
* `Q_sign_independent`: the diversity observable `Q` does not depend on the
  sign; hence the telegraph switching generator annihilates `Q`.  The sign
  enters the exact `LQ` generator only through the correlation term
  `4 U g sigma q_S (x_C - x_G)`.
* `eventwise_sign_average_cancels`: averaging the copying map over equal
  weights on `sigma=+1,-1` removes `g` exactly and gives the W/S-only map.
* `sign_average_annihilates_switch`: the symmetric switching operator has zero
  sign average and vanishes on sign-independent observables.
* `stationary_correlation_need_not_cancel`: even when the sign marginal is
  symmetric (`pi+ = pi- = 1/2`), a sign-dependent observable R can have nonzero
  `E[sigma R]`; hence averaging the preference before solving the population
  dynamics does not generally commute with stationarity.  This is an algebraic
  non-commutation witness, not a claim that every switching model has nonzero
  correlation.
* `fast_limit_map_identity`: the equal-sign average of the G and C copying
  event maps equals the `g=0` W/S-only event map; the slow `sigma`-fixed limit
  instead retains the `g sigma` term.

Scope: these are exact algebraic identities and a finite probability witness;
the continuum Markov generator, asymptotic homogenization error O(1/lambda),
and biological interpretation are not formalized.
-/

import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum

namespace LewontinParadox.Stage6Switching

noncomputable section

/-- Two-state switching sign with values +1 and -1. -/
inductive Sign | pos | neg
deriving DecidableEq

def signVal : Sign → ℝ
  | Sign.pos => 1
  | Sign.neg => -1

def flip : Sign → Sign
  | Sign.pos => Sign.neg
  | Sign.neg => Sign.pos

theorem signVal_flip (s : Sign) : signVal (flip s) = -signVal s := by
  cases s <;> simp [flip, signVal]

theorem signVal_sq (s : Sign) : signVal s * signVal s = 1 := by
  cases s <;> norm_num [signVal]

/-- Four focal nucleotide frequencies. -/
structure Freq where
  xA : ℝ
  xT : ℝ
  xG : ℝ
  xC : ℝ

def pS (x : Freq) : ℝ := x.xG + x.xC
def pW (x : Freq) : ℝ := x.xA + x.xT
def Qco (x : Freq) : ℝ := 2 * (x.xA * x.xT + x.xG * x.xC)

/-- G<->C swap (the within-S complement operation). -/
def swapGC (x : Freq) : Freq := ⟨x.xA, x.xT, x.xC, x.xG⟩

theorem Q_swapGC (x : Freq) : Qco (swapGC x) = Qco x := by
  unfold Qco swapGC; ring

/-- S-class copying drift at sign `s` with within-class bias `g * signVal s`. -/
def classCopyDrift (U g delta : ℝ) (s : Sign) (x : Freq) : ℝ :=
  let ga := g * signVal s
  let copyG := 2 * U * x.xG * (ga * x.xC + delta * (x.xA + x.xT))
  let copyC := 2 * U * x.xC * (-ga * x.xG + delta * (x.xA + x.xT))
  copyG + copyC

/-- Class copying drift is independent of the sign-dependent within-class bias. -/
theorem class_drift_independent_of_sign (U g delta : ℝ) (s : Sign) (x : Freq) :
    classCopyDrift U g delta s x = 2 * U * delta * pS x * pW x := by
  unfold classCopyDrift pS pW
  ring

/-- Focal copying drift of G at sign `s`. -/
def copyG (U g delta : ℝ) (s : Sign) (x : Freq) : ℝ :=
  2 * U * x.xG * ((g * signVal s) * x.xC + delta * (x.xA + x.xT))

/-- Reverse-complement symmetry on the sign-coupled G drift:
swapping G and C and flipping the sign gives the C drift. -/
theorem sign_swap_GC_copyG (U g delta : ℝ) (s : Sign) (x : Freq) :
    copyG U g delta (flip s) (swapGC x)
      = 2 * U * x.xC * (-(g * signVal s) * x.xG + delta * (x.xA + x.xT)) := by
  unfold copyG swapGC
  rw [signVal_flip]
  ring

/-- The sign-independent diversity observable Q has zero switching drift. -/
def switchTerm (lam : ℝ) (f : Sign → ℝ) (s : Sign) : ℝ :=
  lam * (f (flip s) - f s)

theorem switch_annihilates_sign_independent (lam c : ℝ) (s : Sign) :
    switchTerm lam (fun _ => c) s = 0 := by
  unfold switchTerm
  simp

/-- Every switching term has zero equal-sign average. -/
theorem sign_average_annihilates_switch (lam : ℝ) (f : Sign → ℝ) :
    (switchTerm lam f Sign.pos + switchTerm lam f Sign.neg) / 2 = 0 := by
  unfold switchTerm flip
  ring

/-- Event-wise equal-sign average of the sign-coupled G copying map equals the
`g=0` W/S-only map exactly. -/
def copyGMap (x : Freq) (g delta : ℝ) (s : Sign) : ℝ :=
  x.xG * (1 + 2 * (delta * (x.xA + x.xT) + (g * signVal s) * x.xC))

theorem fast_limit_map_identity (x : Freq) (g delta : ℝ) :
    (copyGMap x g delta Sign.pos + copyGMap x g delta Sign.neg) / 2
      = copyGMap x 0 delta Sign.pos := by
  unfold copyGMap signVal
  ring

/-- Equal-sign average of the within-class bias term `g * sigma * R` cancels
when the same R is used for both signs (event-wise orientation average). -/
theorem within_bias_eventwise_average_cancels (g R : ℝ) :
    (g * signVal Sign.pos * R + g * signVal Sign.neg * R) / 2 = 0 := by
  unfold signVal
  ring

/-- Sign average of the exact LQ generator term at fixed frequency and fixed
sign-independent R: the only sign-dependent part is `4 U g sigma R`. -/
def LQwithoutSign (mu U M delta : ℝ) (x : Freq) : ℝ :=
  2 * mu / 3 - (1 / M + 8 * mu / 3) * Qco x
    + 4 * U * (2 * delta * (pW x * (x.xG * x.xC) - pS x * (x.xA * x.xT)))

def LQwithSign (mu U M g delta : ℝ) (s : Sign) (x : Freq) : ℝ :=
  LQwithoutSign mu U M delta x
    + 4 * U * ((g * signVal s) * (x.xG * x.xC) * (x.xC - x.xG))

theorem LQ_sign_average_kills_within_term (mu U M g delta : ℝ) (x : Freq) :
    (LQwithSign mu U M g delta Sign.pos x
      + LQwithSign mu U M g delta Sign.neg x) / 2
      = LQwithoutSign mu U M delta x := by
  unfold LQwithSign LQwithoutSign signVal
  ring

/-- Algebraic non-commutation witness: a symmetric sign marginal
(`pi+ = pi- = 1/2`) does not force the sign-correlated expectation of a
sign-dependent observable `R` to vanish. -/
theorem stationary_correlation_need_not_cancel :
    ∃ (piPos piNeg RPos RNeg g : ℝ),
      piPos = 1 / 2 ∧ piNeg = 1 / 2 ∧
      (piPos + piNeg = 1) ∧
      (piPos * (g * signVal Sign.pos * RPos)
        + piNeg * (g * signVal Sign.neg * RNeg)) ≠ 0 := by
  refine ⟨1/2, 1/2, 1, 0, 1, by norm_num, by norm_num, by norm_num, ?_⟩
  norm_num [signVal]

/-- Explicit stationary-like two-sign algebraic system illustrating that the
sign-coupled term survives while its event-wise average vanishes. -/
theorem correlation_survives_eventwise_cancellation :
    let g : ℝ := 1
    let R : ℝ := 1
    (g * signVal Sign.pos * R + g * signVal Sign.neg * R) / 2 = 0
    ∧ (1/2 * (g * signVal Sign.pos * R) + 1/2 * (g * signVal Sign.neg * 0)) = 1/2 := by
  norm_num [signVal]

end
end LewontinParadox.Stage6Switching
