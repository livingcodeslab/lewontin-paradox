/-
# Stage 4 collective transmission suppression bound

These results formalize the Stage 4 stationary class-copying suppression
argument *from microscopic copying definitions*: an arbitrary finite
haplotype space with four focal bases and any finite neighbour-configuration
space, a bounded directed copying kernel `q(a,b)` with
`|q(a,b) - 1/2| <= deltaMax`, and event fraction `u`.  From the microscopic
replacement flux we derive `|B_b| <= 2 u deltaMax x_b` for focal base drift,
hence `|C_Q| <= 4 u deltaMax Q_co`, and combine this with the stationary
moment balance
  Q_co * (1/M + 8*mu/3) = 2*mu/3 + C_Q
to obtain the universal lower bound and target-specific necessary thresholds.
The bound is independent of the number and nature of neighbouring sites and
of phase coherence.  A second theorem states the pointwise generator application as
LQ = 2mu/3 - (1/M+8mu/3)Q + C (NOT a pointwise zero balance; monomorphic
states have Q=C=0 but LQ=2mu/3>0), imposes stationary expectation
sum pi LQ = 0 and sum pi = 1, averages the identity to obtain the expected
moment balance, and then applies the pointwise copying bound to E[Q_co].
The pointwise diffusion generator identity itself is stated as a hypothesis;
the module does not formalize the full multi-locus diffusion or numerical
simulation.  The result is necessary only, not sufficient, does not cover
direct within-class transmission discrimination, and the benchmark-only
threshold obtained from it is non-binding.
-/

import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Fintype.Prod
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

open Finset
open scoped BigOperators

namespace LewontinParadox.Stage4CollectiveBound

noncomputable section

/-- Focal bases A,T,G,C indexed 0..3. -/
abbrev Base := Fin 4

/-- Microscopic copying drift of haplotype `h` from ordered replacement flux:
`u p_h [sum_b p_b q(h,b) - sum_a p_a q(a,h)]`.  With `q=1/2+hdir` and
antisymmetric `hdir`, this is the usual `2 u delta p_h phi(h)`. -/
def copyingDrift {H : Type*} [Fintype H] (p : H → ℝ) (q : H → H → ℝ)
    (u : ℝ) (h : H) : ℝ :=
  u * p h * ((∑ h', p h' * q h h') - (∑ h', p h' * q h' h))

/-- Bound on one directed q-sum deviation from 1/2. -/
lemma abs_sum_q_sub_half {H : Type*} [Fintype H]
    (p : H → ℝ) (q : H → H → ℝ) {δ : ℝ}
    (hp_nonneg : ∀ h, 0 ≤ p h) (hp_sum : ∑ h, p h = 1)
    (hq : ∀ a b, |q a b - 1/2| ≤ δ) (a : H) :
    |(∑ h', p h' * q a h') - 1/2| ≤ δ := by
  classical
  have hhalf : (∑ h', p h' * (1/2 : ℝ)) = 1 / 2 := by
    rw [← Finset.sum_mul, hp_sum]
    norm_num
  have hrewrite : (∑ h', p h' * q a h') - 1/2
      = ∑ h', p h' * (q a h' - 1/2) := by
    calc
      (∑ h', p h' * q a h') - 1/2
          = (∑ h', p h' * q a h') - (∑ h', p h' * (1/2 : ℝ)) := by rw [hhalf]
      _ = ∑ h', (p h' * q a h' - p h' * (1/2 : ℝ)) := by
            rw [Finset.sum_sub_distrib]
      _ = ∑ h', p h' * (q a h' - 1/2) := by
            refine Finset.sum_congr rfl (fun x _ => ?_)
            ring
  have hbound : ∑ h', |p h' * (q a h' - 1/2)| ≤ δ := by
    calc
      ∑ h', |p h' * (q a h' - 1/2)|
          = ∑ h', p h' * |q a h' - 1/2| := by
              refine Finset.sum_congr rfl (fun x _ => ?_)
              rw [abs_mul, abs_of_nonneg (hp_nonneg x)]
      _ ≤ ∑ h', p h' * δ := by
              refine Finset.sum_le_sum (fun x _ => ?_)
              exact mul_le_mul_of_nonneg_left (hq a x) (hp_nonneg x)
      _ = (∑ h', p h') * δ := by rw [Finset.sum_mul]
      _ = δ := by rw [hp_sum, one_mul]
  calc
    |(∑ h', p h' * q a h') - 1/2|
        = |∑ h', p h' * (q a h' - 1/2)| := by rw [hrewrite]
    _ ≤ ∑ h', |p h' * (q a h' - 1/2)| :=
        Finset.abs_sum_le_sum_abs (fun x => p x * (q a x - 1/2)) Finset.univ
    _ ≤ δ := hbound

/-- Microscopic copying drift of one haplotype is bounded by
`2 u deltaMax p_h` when every directed kernel entry is within `deltaMax` of 1/2. -/
lemma abs_copyingDrift_le {H : Type*} [Fintype H]
    (p : H → ℝ) (q : H → H → ℝ) (u : ℝ) {δ : ℝ}
    (hu : 0 ≤ u)
    (hp_nonneg : ∀ h, 0 ≤ p h) (hp_sum : ∑ h, p h = 1)
    (hq : ∀ a b, |q a b - 1/2| ≤ δ) (h : H) :
    |copyingDrift p q u h| ≤ 2 * u * δ * p h := by
  classical
  have hA := abs_sum_q_sub_half p q hp_nonneg hp_sum hq h
  have hB := abs_sum_q_sub_half p (fun a b => q b a) hp_nonneg hp_sum
    (fun a b => hq b a) h
  have hdiff : |(∑ h', p h' * q h h') - (∑ h', p h' * q h' h)| ≤ 2 * δ := by
    have hrew : (∑ h', p h' * q h h') - (∑ h', p h' * q h' h)
        = ((∑ h', p h' * q h h') - 1/2)
          - ((∑ h', p h' * q h' h) - 1/2) := by ring
    rw [hrew]
    calc
      |((∑ h', p h' * q h h') - 1/2)
          - ((∑ h', p h' * q h' h) - 1/2)|
          ≤ |(∑ h', p h' * q h h') - 1/2|
            + |(∑ h', p h' * q h' h) - 1/2| := abs_sub _ _
      _ ≤ δ + δ := add_le_add hA hB
      _ = 2 * δ := by ring
  unfold copyingDrift
  rw [abs_mul, abs_of_nonneg (mul_nonneg hu (hp_nonneg h))]
  calc
    (u * p h) * |(∑ h', p h' * q h h') - (∑ h', p h' * q h' h)|
        ≤ (u * p h) * (2 * δ) :=
          mul_le_mul_of_nonneg_left hdiff (mul_nonneg hu (hp_nonneg h))
    _ = 2 * u * δ * p h := by ring

/-- Focal-base marginal frequency for an arbitrary finite neighbour space `Y`. -/
def focalFreq {Y : Type*} [Fintype Y] (p : Base × Y → ℝ) (b : Base) : ℝ :=
  ∑ y : Y, p (b, y)

/-- Focal-base copying drift summed over all neighbour configurations. -/
def baseCopyingDrift {Y : Type*} [Fintype Y]
    (p : Base × Y → ℝ) (q : Base × Y → Base × Y → ℝ) (u : ℝ) (b : Base) : ℝ :=
  ∑ y : Y, copyingDrift p q u (b, y)

/-- Base copying drift bound from the microscopic kernel, independent of `Y`. -/
lemma abs_baseCopyingDrift_le {Y : Type*} [Fintype Y]
    (p : Base × Y → ℝ) (q : Base × Y → Base × Y → ℝ) (u : ℝ) {δ : ℝ}
    (hu : 0 ≤ u) (_hδ : 0 ≤ δ)
    (hp_nonneg : ∀ h, 0 ≤ p h) (hp_sum : ∑ h : Base × Y, p h = 1)
    (hq : ∀ a b, |q a b - 1/2| ≤ δ) (b : Base) :
    |baseCopyingDrift p q u b| ≤ 2 * u * δ * focalFreq p b := by
  classical
  calc
    |∑ y : Y, copyingDrift p q u (b, y)|
        ≤ ∑ y : Y, |copyingDrift p q u (b, y)| :=
          Finset.abs_sum_le_sum_abs (fun y => copyingDrift p q u (b, y)) Finset.univ
    _ ≤ ∑ y : Y, 2 * u * δ * p (b, y) := by
          refine Finset.sum_le_sum (fun y _ => ?_)
          exact abs_copyingDrift_le p q u hu hp_nonneg hp_sum hq (b, y)
    _ = 2 * u * δ * focalFreq p b := by
          unfold focalFreq
          rw [Finset.mul_sum]

/-- GC-conserving component `Q_co = 2(x_A x_T + x_G x_C)`. -/
def Qco (x : Base → ℝ) : ℝ :=
  2 * (x 0 * x 1 + x 2 * x 3)

/-- Copying contribution `C_Q` to the `Q_co` moment balance from focal base
drift `B_b`. -/
def CQco (x B : Base → ℝ) : ℝ :=
  2 * (B 0 * x 1 + B 1 * x 0 + B 2 * x 3 + B 3 * x 2)

/-- Algebraic implication of four base drift bounds on the `Q_co` copying term:
`|C_Q| <= 4 u deltaMax Q_co`. -/
theorem copying_CQ_bound_of_base_bounds
    {x0 x1 x2 x3 B0 B1 B2 B3 u δ : ℝ}
    (hx0 : 0 ≤ x0) (hx1 : 0 ≤ x1) (hx2 : 0 ≤ x2) (hx3 : 0 ≤ x3)
    (_hu : 0 ≤ u) (_hδ : 0 ≤ δ)
    (hB0 : |B0| ≤ 2 * u * δ * x0)
    (hB1 : |B1| ≤ 2 * u * δ * x1)
    (hB2 : |B2| ≤ 2 * u * δ * x2)
    (hB3 : |B3| ≤ 2 * u * δ * x3) :
    |2 * (B0 * x1 + B1 * x0 + B2 * x3 + B3 * x2)|
      ≤ 4 * u * δ * (2 * (x0 * x1 + x2 * x3)) := by
  have h0 : |B0 * x1| ≤ 2 * u * δ * x0 * x1 := by
    rw [abs_mul, abs_of_nonneg hx1]
    calc
      |B0| * x1 ≤ (2 * u * δ * x0) * x1 := mul_le_mul_of_nonneg_right hB0 hx1
      _ = 2 * u * δ * x0 * x1 := by ring
  have h1 : |B1 * x0| ≤ 2 * u * δ * x1 * x0 := by
    rw [abs_mul, abs_of_nonneg hx0]
    calc
      |B1| * x0 ≤ (2 * u * δ * x1) * x0 := mul_le_mul_of_nonneg_right hB1 hx0
      _ = 2 * u * δ * x1 * x0 := by ring
  have h2 : |B2 * x3| ≤ 2 * u * δ * x2 * x3 := by
    rw [abs_mul, abs_of_nonneg hx3]
    calc
      |B2| * x3 ≤ (2 * u * δ * x2) * x3 := mul_le_mul_of_nonneg_right hB2 hx3
      _ = 2 * u * δ * x2 * x3 := by ring
  have h3 : |B3 * x2| ≤ 2 * u * δ * x3 * x2 := by
    rw [abs_mul, abs_of_nonneg hx2]
    calc
      |B3| * x2 ≤ (2 * u * δ * x3) * x2 := mul_le_mul_of_nonneg_right hB3 hx2
      _ = 2 * u * δ * x3 * x2 := by ring
  have hsum : |B0 * x1 + B1 * x0 + B2 * x3 + B3 * x2|
      ≤ 4 * u * δ * (x0 * x1 + x2 * x3) := by
    have htri : |B0 * x1 + B1 * x0 + B2 * x3 + B3 * x2|
        ≤ |B0 * x1| + |B1 * x0| + |B2 * x3| + |B3 * x2| := by
      calc
        |B0 * x1 + B1 * x0 + B2 * x3 + B3 * x2|
            ≤ |B0 * x1 + B1 * x0 + B2 * x3| + |B3 * x2| := abs_add_le _ _
        _ ≤ (|B0 * x1 + B1 * x0| + |B2 * x3|) + |B3 * x2| := by
              gcongr
              exact abs_add_le _ _
        _ ≤ ((|B0 * x1| + |B1 * x0|) + |B2 * x3|) + |B3 * x2| := by
              gcongr
              exact abs_add_le _ _
        _ = |B0 * x1| + |B1 * x0| + |B2 * x3| + |B3 * x2| := by ring
    calc
      |B0 * x1 + B1 * x0 + B2 * x3 + B3 * x2|
          ≤ |B0 * x1| + |B1 * x0| + |B2 * x3| + |B3 * x2| := htri
      _ ≤ (2 * u * δ * x0 * x1) + (2 * u * δ * x1 * x0)
            + (2 * u * δ * x2 * x3) + (2 * u * δ * x3 * x2) := by
          gcongr
      _ = 4 * u * δ * (x0 * x1 + x2 * x3) := by ring
  calc
    |2 * (B0 * x1 + B1 * x0 + B2 * x3 + B3 * x2)|
        = 2 * |B0 * x1 + B1 * x0 + B2 * x3 + B3 * x2| := by
          rw [abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 2)]
    _ ≤ 2 * (4 * u * δ * (x0 * x1 + x2 * x3)) :=
          mul_le_mul_of_nonneg_left hsum (by norm_num)
    _ = 4 * u * δ * (2 * (x0 * x1 + x2 * x3)) := by ring

/-- Coverage-compatible focal-base drift from a bounded directed pair kernel
`hdir(a,r)`.  Any convex mixture of covered-site score comparisons gives this
form for focal base drift with `|hdir(a,r)|<=deltaMax` independent of how many
neighbours are covered. -/
noncomputable def pairFocalDrift {H : Type*} [Fintype H]
    (base : H → Base) (p : H → ℝ) (hdir : H → H → ℝ) (u : ℝ) (b : Base) : ℝ :=
  u * ∑ a : H, ∑ r : H, p a * p r * hdir a r *
    ((if base a = b then (1 : ℝ) else 0) - (if base r = b then (1 : ℝ) else 0))

/-- Coverage-compatible microscopic focal-drift bound: for any finite
haplotype space, base assignment, probability vector, and bounded pair kernel
`|hdir|<=delta`, the focal base drift is at most `2 u delta x_b`. -/
lemma abs_pairFocalDrift_le {H : Type*} [Fintype H]
    (base : H → Base) (p : H → ℝ) (hdir : H → H → ℝ) (u : ℝ) {δ : ℝ}
    (hu : 0 ≤ u) (hδ : 0 ≤ δ)
    (hp_nonneg : ∀ h, 0 ≤ p h) (hp_sum : ∑ h, p h = 1)
    (hh : ∀ a r, |hdir a r| ≤ δ) (b : Base) :
    |pairFocalDrift base p hdir u b| ≤
      2 * u * δ * (∑ h : H, if base h = b then p h else 0) := by
  classical
  let I : H → ℝ := fun h => if base h = b then (1 : ℝ) else 0
  let xb : ℝ := ∑ h : H, I h * p h
  have hI_nonneg : ∀ h : H, 0 ≤ I h := by
    intro h; unfold I; split_ifs <;> norm_num
  have hxbf : (∑ h : H, if base h = b then p h else 0) = xb := by
    unfold xb I
    refine Finset.sum_congr rfl (fun h _ => ?_)
    split_ifs <;> ring
  have hIdiff : ∀ a r : H, |I a - I r| ≤ I a + I r := by
    intro a r; unfold I; split_ifs <;> norm_num
  have hfirst : (∑ a : H, ∑ r : H, p a * p r * I a) = xb := by
    have hinner : ∀ a : H, (∑ r : H, p a * p r * I a) = p a * I a := by
      intro a
      calc
        ∑ r : H, p a * p r * I a
            = (p a * I a) * ∑ r : H, p r := by
                rw [Finset.mul_sum]
                refine Finset.sum_congr rfl (fun r _ => ?_); ring
        _ = p a * I a := by rw [hp_sum, mul_one]
    calc
      ∑ a : H, ∑ r : H, p a * p r * I a
          = ∑ a : H, p a * I a := Finset.sum_congr rfl (fun a _ => hinner a)
      _ = xb := by
            unfold xb
            refine Finset.sum_congr rfl (fun h _ => ?_); ring
  have hsecond : (∑ a : H, ∑ r : H, p a * p r * I r) = xb := by
    rw [Finset.sum_comm]
    calc
      ∑ r : H, ∑ a : H, p a * p r * I r
          = ∑ r : H, p r * I r := by
              refine Finset.sum_congr rfl (fun r _ => ?_)
              calc
                ∑ a : H, p a * p r * I r
                    = (p r * I r) * ∑ a : H, p a := by
                        rw [Finset.mul_sum]
                        refine Finset.sum_congr rfl (fun a _ => ?_); ring
                _ = p r * I r := by rw [hp_sum, mul_one]
      _ = xb := by
            unfold xb
            refine Finset.sum_congr rfl (fun h _ => ?_); ring
  have hsum_ind : (∑ a : H, ∑ r : H, p a * p r * (I a + I r)) = 2 * xb := by
    calc
      ∑ a : H, ∑ r : H, p a * p r * (I a + I r)
          = ∑ a : H, ∑ r : H, (p a * p r * I a + p a * p r * I r) := by
              refine Finset.sum_congr rfl (fun a _ => Finset.sum_congr rfl (fun r _ => ?_)); ring
      _ = (∑ a : H, ∑ r : H, p a * p r * I a)
            + (∑ a : H, ∑ r : H, p a * p r * I r) := by
              rw [← Finset.sum_add_distrib]
              refine Finset.sum_congr rfl (fun a _ => ?_)
              rw [Finset.sum_add_distrib]
      _ = 2 * xb := by rw [hfirst, hsecond]; ring
  have hterm : ∀ a r : H,
      |p a * p r * hdir a r * (I a - I r)|
        ≤ δ * (p a * p r * (I a + I r)) := by
    intro a r
    have hpa : 0 ≤ p a := hp_nonneg a
    have hpr : 0 ≤ p r := hp_nonneg r
    have hpp : 0 ≤ p a * p r := mul_nonneg hpa hpr
    have habs : |p a * p r * hdir a r * (I a - I r)|
        = (p a * p r) * |hdir a r| * |I a - I r| := by
      rw [abs_mul, abs_mul, abs_mul]
      rw [abs_of_nonneg hpa, abs_of_nonneg hpr]
    rw [habs]
    have hstep1 : (p a * p r) * |hdir a r| ≤ (p a * p r) * δ :=
      mul_le_mul_of_nonneg_left (hh a r) hpp
    have hstep2 : ((p a * p r) * |hdir a r|) * |I a - I r|
        ≤ ((p a * p r) * δ) * (I a + I r) :=
      mul_le_mul hstep1 (hIdiff a r) (abs_nonneg _) (mul_nonneg hpp hδ)
    nlinarith [hstep2]
  have hinner_sum : ∀ a : H,
      |∑ r : H, p a * p r * hdir a r * (I a - I r)|
        ≤ δ * (p a * ∑ r : H, p r * (I a + I r)) := by
    intro a
    calc
      |∑ r : H, p a * p r * hdir a r * (I a - I r)|
          ≤ ∑ r : H, |p a * p r * hdir a r * (I a - I r)| :=
            Finset.abs_sum_le_sum_abs (fun r => p a * p r * hdir a r * (I a - I r)) Finset.univ
      _ ≤ ∑ r : H, δ * (p a * p r * (I a + I r)) :=
            Finset.sum_le_sum (fun r _ => hterm a r)
      _ = δ * (p a * ∑ r : H, p r * (I a + I r)) := by
            rw [Finset.mul_sum]
            rw [Finset.mul_sum]
            refine Finset.sum_congr rfl (fun r _ => ?_); ring
  have houter : |∑ a : H, ∑ r : H, p a * p r * hdir a r * (I a - I r)|
      ≤ δ * (∑ a : H, p a * ∑ r : H, p r * (I a + I r)) := by
    calc
      |∑ a : H, ∑ r : H, p a * p r * hdir a r * (I a - I r)|
          ≤ ∑ a : H, |∑ r : H, p a * p r * hdir a r * (I a - I r)| :=
            Finset.abs_sum_le_sum_abs
              (fun a => ∑ r : H, p a * p r * hdir a r * (I a - I r)) Finset.univ
      _ ≤ ∑ a : H, δ * (p a * ∑ r : H, p r * (I a + I r)) :=
            Finset.sum_le_sum (fun a _ => hinner_sum a)
      _ = δ * (∑ a : H, p a * ∑ r : H, p r * (I a + I r)) := by
            rw [Finset.mul_sum]
  have hsum_pull : (∑ a : H, p a * ∑ r : H, p r * (I a + I r))
      = ∑ a : H, ∑ r : H, p a * p r * (I a + I r) := by
    refine Finset.sum_congr rfl (fun a _ => ?_)
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl (fun r _ => ?_); ring
  unfold pairFocalDrift
  rw [abs_mul, abs_of_nonneg hu]
  calc
    u * |∑ a : H, ∑ r : H, p a * p r * hdir a r * (I a - I r)|
        ≤ u * (δ * (∑ a : H, p a * ∑ r : H, p r * (I a + I r))) :=
          mul_le_mul_of_nonneg_left houter hu
    _ = u * (δ * (2 * xb)) := by rw [hsum_pull, hsum_ind]
    _ = 2 * u * δ * xb := by ring
    _ = 2 * u * δ * (∑ h : H, if base h = b then p h else 0) := by rw [hxbf]

/-- `Q_co` is nonnegative for nonnegative focal frequencies. -/
lemma Qco_nonneg {x : Base → ℝ} (hx : ∀ b, 0 ≤ x b) : 0 ≤ Qco x := by
  unfold Qco
  have h0 := hx 0; have h1 := hx 1; have h2 := hx 2; have h3 := hx 3
  nlinarith [mul_nonneg h0 h1, mul_nonneg h2 h3]

/-- The microscopic copying definition implies `|C_Q| <= 4 u deltaMax Q_co`
for any finite neighbour space `Y`, bounded directed copying kernel, and
four-base focal marginals. -/
theorem microscopic_copying_cq_bound {Y : Type*} [Fintype Y]
    (p : Base × Y → ℝ) (q : Base × Y → Base × Y → ℝ) (u : ℝ) {δ : ℝ}
    (hu : 0 ≤ u) (hδ : 0 ≤ δ)
    (hp_nonneg : ∀ h, 0 ≤ p h) (hp_sum : ∑ h : Base × Y, p h = 1)
    (hq : ∀ a b, |q a b - 1/2| ≤ δ) :
    |CQco (focalFreq p) (baseCopyingDrift p q u)|
      ≤ 4 * u * δ * Qco (focalFreq p) := by
  have hb0 := abs_baseCopyingDrift_le p q u hu hδ hp_nonneg hp_sum hq 0
  have hb1 := abs_baseCopyingDrift_le p q u hu hδ hp_nonneg hp_sum hq 1
  have hb2 := abs_baseCopyingDrift_le p q u hu hδ hp_nonneg hp_sum hq 2
  have hb3 := abs_baseCopyingDrift_le p q u hu hδ hp_nonneg hp_sum hq 3
  have hx0 : 0 ≤ focalFreq p 0 :=
    Finset.sum_nonneg (fun y _ => hp_nonneg (0, y))
  have hx1 : 0 ≤ focalFreq p 1 :=
    Finset.sum_nonneg (fun y _ => hp_nonneg (1, y))
  have hx2 : 0 ≤ focalFreq p 2 :=
    Finset.sum_nonneg (fun y _ => hp_nonneg (2, y))
  have hx3 : 0 ≤ focalFreq p 3 :=
    Finset.sum_nonneg (fun y _ => hp_nonneg (3, y))
  unfold CQco Qco
  exact copying_CQ_bound_of_base_bounds hx0 hx1 hx2 hx3 hu hδ hb0 hb1 hb2 hb3

/-- Target-specific necessary threshold on `u*deltaMax` from the microscopic
copying kernel and stationary moment balance. -/
theorem microscopic_necessary_u_delta_threshold {Y : Type*} [Fintype Y]
    (p : Base × Y → ℝ) (q : Base × Y → Base × Y → ℝ) (u : ℝ) {M mu δ T : ℝ}
    (hM : 0 < M) (hmu : 0 < mu) (hu : 0 ≤ u) (hδ : 0 ≤ δ)
    (hT : 0 < T) (hp_nonneg : ∀ h, 0 ≤ p h) (hp_sum : ∑ h : Base × Y, p h = 1)
    (hq : ∀ a b, |q a b - 1/2| ≤ δ)
    (hbalance : Qco (focalFreq p) * (1 / M + 8 * mu / 3)
      = 2 * mu / 3 + CQco (focalFreq p) (baseCopyingDrift p q u))
    (hQT : Qco (focalFreq p) ≤ T) :
    ((2 * mu / 3) / T - 1 / M - 8 * mu / 3) / 4 ≤ u * δ := by
  have hCQ := microscopic_copying_cq_bound p q u hu hδ hp_nonneg hp_sum hq
  have hQnonneg : 0 ≤ Qco (focalFreq p) := Qco_nonneg (fun b =>
    Finset.sum_nonneg (fun y _ => hp_nonneg (b, y)))
  have hbound : -4 * u * δ * Qco (focalFreq p) ≤
      CQco (focalFreq p) (baseCopyingDrift p q u) := by
    have hneg := neg_abs_le (CQco (focalFreq p) (baseCopyingDrift p q u))
    linarith [hCQ, hneg]
  have hden : 0 < 1 / M + 8 * mu / 3 + 4 * u * δ := by positivity
  have hL : (2 * mu / 3) / (1 / M + 8 * mu / 3 + 4 * u * δ)
      ≤ Qco (focalFreq p) := by
    rw [div_le_iff₀ hden]
    have hprod : Qco (focalFreq p) * (1 / M + 8 * mu / 3 + 4 * u * δ)
        = Qco (focalFreq p) * (1 / M + 8 * mu / 3)
          + 4 * u * δ * Qco (focalFreq p) := by ring
    nlinarith [hbalance, hbound, hprod]
  have hLT : (2 * mu / 3) / (1 / M + 8 * mu / 3 + 4 * u * δ) ≤ T :=
    le_trans hL hQT
  rw [div_le_iff₀ hden] at hLT
  have hTne : T ≠ 0 := ne_of_gt hT
  have hrewrite : ((2 * mu / 3) / T - 1 / M - 8 * mu / 3) / 4
      = (2 * mu / 3 - T * (1 / M + 8 * mu / 3)) / (4 * T) := by
    field_simp [hTne]
    ring
  rw [hrewrite]
  rw [div_le_iff₀ (by positivity : (0 : ℝ) < 4 * T)]
  nlinarith [hLT]

/-- Direct state-level form of the lower bound obtained from the microscopic
copying definition: for any finite neighbour space `Y` and distribution/kernel
satisfying the stationary balance and bounded directed copying, the focal
GC-conserving component obeys the bound independent of `Y` and phase. -/
theorem collective_bound_uniform_in_neighbor_space {Y : Type*} [Fintype Y]
    (p : Base × Y → ℝ) (q : Base × Y → Base × Y → ℝ) (u : ℝ)
    {M mu δ : ℝ}
    (hM : 0 < M) (hmu : 0 < mu) (hu : 0 ≤ u) (hδ : 0 ≤ δ)
    (hp_nonneg : ∀ h, 0 ≤ p h) (hp_sum : ∑ h : Base × Y, p h = 1)
    (hq : ∀ a b, |q a b - 1/2| ≤ δ)
    (hbalance : Qco (focalFreq p) * (1 / M + 8 * mu / 3)
      = 2 * mu / 3 + CQco (focalFreq p) (baseCopyingDrift p q u)) :
    (2 * mu / 3) / (1 / M + 8 * mu / 3 + 4 * u * δ)
      ≤ Qco (focalFreq p) := by
  have hCQ := microscopic_copying_cq_bound p q u hu hδ hp_nonneg hp_sum hq
  have hQnonneg : 0 ≤ Qco (focalFreq p) := Qco_nonneg (fun b =>
    Finset.sum_nonneg (fun y _ => hp_nonneg (b, y)))
  have hbound : -4 * u * δ * Qco (focalFreq p) ≤
      CQco (focalFreq p) (baseCopyingDrift p q u) := by
    have hneg := neg_abs_le (CQco (focalFreq p) (baseCopyingDrift p q u))
    linarith [hCQ, hneg]
  have hden : 0 < 1 / M + 8 * mu / 3 + 4 * u * δ := by positivity
  rw [div_le_iff₀ hden]
  have hprod : Qco (focalFreq p) * (1 / M + 8 * mu / 3 + 4 * u * δ)
      = Qco (focalFreq p) * (1 / M + 8 * mu / 3)
        + 4 * u * δ * Qco (focalFreq p) := by ring
  nlinarith [hbalance, hbound, hprod]

/-- Probability-cap corollary: `deltaMax <= 1/2` converts the target-specific
`u*deltaMax` necessary condition into a necessary lower bound on event rate. -/
theorem necessary_event_rate_at_max_bias {Y : Type*} [Fintype Y]
    (p : Base × Y → ℝ) (q : Base × Y → Base × Y → ℝ) (u : ℝ)
    {M mu δ T : ℝ}
    (hM : 0 < M) (hmu : 0 < mu) (hu : 0 ≤ u) (hδ : 0 ≤ δ) (hdeltaCap : δ ≤ 1 / 2)
    (hT : 0 < T) (hp_nonneg : ∀ h, 0 ≤ p h) (hp_sum : ∑ h : Base × Y, p h = 1)
    (hq : ∀ a b, |q a b - 1/2| ≤ δ)
    (hbalance : Qco (focalFreq p) * (1 / M + 8 * mu / 3)
      = 2 * mu / 3 + CQco (focalFreq p) (baseCopyingDrift p q u))
    (hQT : Qco (focalFreq p) ≤ T) :
    ((2 * mu / 3) / T - 1 / M - 8 * mu / 3) / 2 ≤ u := by
  have hnec := microscopic_necessary_u_delta_threshold p q u hM hmu hu hδ hT
    hp_nonneg hp_sum hq hbalance hQT
  have hmul : u * δ ≤ u * (1 / 2) := mul_le_mul_of_nonneg_left hdeltaCap hu
  linarith

/-- Finite-state stationary expectation of `Q_co` and `C_Q`.  The pointwise
generator application is `LQ = 2mu/3 - (1/M + 8mu/3) Q + C` (not a pointwise
zero balance; e.g. at a monomorphic state Q=C=0 but LQ=2mu/3>0).  Stationarity
gives `sum omega, pi omega * LQ omega = 0`; averaging the pointwise generator
identity over the finite stationary distribution (`sum pi=1`) yields the
expected moment balance `E[Q]*(1/M+8mu/3) = 2mu/3 + E[C]`, and the pointwise
copying-drift bound then yields the lower bound on `E[Q]`. -/
theorem stationary_expectation_q_lower_bound {Ω : Type*} [Fintype Ω]
    (π Q C LQ : Ω → ℝ) {M u δ mu : ℝ}
    (hM : 0 < M) (hmu : 0 < mu) (hu : 0 ≤ u) (hδ : 0 ≤ δ)
    (hπ0 : ∀ ω, 0 ≤ π ω) (hπ1 : ∑ ω, π ω = 1)
    (hQ0 : ∀ ω, 0 ≤ Q ω)
    (hgenerator : ∀ ω, LQ ω = 2 * mu / 3 - (1 / M + 8 * mu / 3) * Q ω + C ω)
    (hstationary : ∑ ω, π ω * LQ ω = 0)
    (hbound : ∀ ω, -4 * u * δ * Q ω ≤ C ω) :
    (2 * mu / 3) / (1 / M + 8 * mu / 3 + 4 * u * δ) ≤ ∑ ω, π ω * Q ω := by
  classical
  let EQ : ℝ := ∑ ω, π ω * Q ω
  let EC : ℝ := ∑ ω, π ω * C ω
  let A : ℝ := 1 / M + 8 * mu / 3
  have hEQ_nonneg : 0 ≤ EQ := by
    refine Finset.sum_nonneg (fun ω _ => mul_nonneg (hπ0 ω) (hQ0 ω))
  have hconst : (∑ ω, π ω * (2 * mu / 3)) = (2 * mu / 3) * (∑ ω, π ω) := by
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl (fun ω _ => by ring)
  have hQsum : (∑ ω, π ω * (A * Q ω)) = A * EQ := by
    unfold EQ A
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl (fun ω _ => ?_); ring
  have hgen_sum : ∑ ω, π ω * LQ ω = 2 * mu / 3 - A * EQ + EC := by
    calc
      ∑ ω, π ω * LQ ω
          = ∑ ω, (π ω * (2 * mu / 3) - π ω * (A * Q ω) + π ω * C ω) := by
              refine Finset.sum_congr rfl (fun ω _ => ?_)
              rw [hgenerator ω]; unfold A; ring
      _ = (∑ ω, π ω * (2 * mu / 3)) - (∑ ω, π ω * (A * Q ω))
            + ∑ ω, π ω * C ω := by
              rw [Finset.sum_add_distrib, Finset.sum_sub_distrib]
      _ = 2 * mu / 3 - A * EQ + EC := by
              rw [hconst, hQsum, hπ1]; ring
  have hbal_sum : EQ * A = 2 * mu / 3 + EC := by
    rw [hstationary] at hgen_sum
    linarith
  have hbound_sum : -4 * u * δ * EQ ≤ EC := by
    have hle : ∑ ω, (-4 * u * δ) * (π ω * Q ω) ≤ ∑ ω, π ω * C ω := by
      refine Finset.sum_le_sum (fun ω _ => ?_)
      have h1 : -4 * u * δ * (π ω * Q ω) = π ω * (-4 * u * δ * Q ω) := by ring
      rw [h1]
      exact mul_le_mul_of_nonneg_left (hbound ω) (hπ0 ω)
    calc
      -4 * u * δ * EQ = ∑ ω, (-4 * u * δ) * (π ω * Q ω) := by
          unfold EQ; rw [Finset.mul_sum]
      _ ≤ EC := hle
  have hden : 0 < A + 4 * u * δ := by
    unfold A; positivity
  have hmain : (2 * mu / 3) / (A + 4 * u * δ) ≤ EQ := by
    rw [div_le_iff₀ hden]
    have hprod : EQ * (A + 4 * u * δ) = EQ * A + 4 * u * δ * EQ := by ring
    nlinarith [hbal_sum, hbound_sum, hprod]
  simpa [EQ, A] using hmain

/-- Under independent fair phase with neighbour mismatch probability `H`, two
neighbours give the marginal focal bias attenuation `G_2(H)=1-H+H^2/2`. -/
noncomputable def twoNeighborPhaseFactor (H : ℝ) : ℝ := 1 - H + H ^ 2 / 2

theorem two_neighbor_phase_factor_bounds {H : ℝ} (h0 : 0 ≤ H) (h1 : H ≤ 1) :
    1 / 2 ≤ twoNeighborPhaseFactor H ∧ twoNeighborPhaseFactor H ≤ 1 := by
  unfold twoNeighborPhaseFactor
  constructor <;> nlinarith

theorem two_neighbor_phase_factor_declines {H1 H2 : ℝ}
    (h12 : H1 ≤ H2) (h2 : H2 ≤ 1) :
    twoNeighborPhaseFactor H2 ≤ twoNeighborPhaseFactor H1 := by
  unfold twoNeighborPhaseFactor
  nlinarith

end

end LewontinParadox.Stage4CollectiveBound
