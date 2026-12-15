import Mathlib

/-!
# Realizability of a linear incompressible Reynolds-stress closure

Research contract over real numbers, not a qualification of the production
SST closure or its floating-point strain reconstruction.

In a principal frame the strain eigenvalues are a, b, c with a+b+c=0.
The eigenvalues of R = (2k/3) I - 2 nu S are 2k/3 - 2 nu a, etc.
The squared Durbin-type sufficient constraint is
6 nu^2 (a^2+b^2+c^2) <= k^2, or nu |S| <= k/sqrt(3),
where |S| = sqrt(2 S:S), as in sst_strain_rate_magnitude.
-/

namespace CFDX.Turbulence

theorem traceless_principal_bound (a b c : ℝ) (h : a + b + c = 0) :
    3 * a^2 ≤ 2 * (a^2 + b^2 + c^2) := by
  have ha : a = -(b+c) := by linarith
  rw [ha]
  nlinarith [sq_nonneg (b-c)]

/-- A nonnegative viscosity satisfying the invariant constraint yields
a nonnegative principal normal stress. -/
theorem invariant_cap_normal_stress (k nu a b c : ℝ)
    (hk : 0 ≤ k) (hnu : 0 ≤ nu) (htrace : a+b+c = 0)
    (hcap : 6 * nu^2 * (a^2+b^2+c^2) ≤ k^2) :
    0 ≤ 2*k/3 - 2*nu*a := by
  have hbound := traceless_principal_bound a b c htrace
  have hmul := mul_le_mul_of_nonneg_left hbound (sq_nonneg nu)
  have hsquare : (3*nu*a)^2 ≤ k^2 := by
    nlinarith only [hmul, hcap]
  by_contra hn
  have hgt : k < 3*nu*a := by linarith
  have hp : 0 < 3*nu*a + k := by linarith
  have hprod := mul_pos (sub_pos.mpr hgt) hp
  nlinarith only [hprod, hsquare]

/-- PSD quadratic form in a principal frame. The orthogonal
diagonalization bridge to arbitrary matrix coordinates is separate. -/
theorem invariant_cap_principal_psd (k nu a b c x y z : ℝ)
    (hk : 0 ≤ k) (hnu : 0 ≤ nu) (htrace : a+b+c = 0)
    (hcap : 6*nu^2*(a^2+b^2+c^2) ≤ k^2) :
    0 ≤ (2*k/3-2*nu*a)*x^2 +
        (2*k/3-2*nu*b)*y^2 + (2*k/3-2*nu*c)*z^2 := by
  have ha := invariant_cap_normal_stress k nu a b c hk hnu htrace hcap
  have hb := invariant_cap_normal_stress k nu b c a hk hnu
    (by linarith) (by linarith)
  have hc := invariant_cap_normal_stress k nu c a b hk hnu
    (by linarith) (by linarith)
  exact add_nonneg
    (add_nonneg (mul_nonneg ha (sq_nonneg x)) (mul_nonneg hb (sq_nonneg y)))
    (mul_nonneg hc (sq_nonneg z))

theorem stress_trace (k nu a b c : ℝ) (htrace : a+b+c = 0) :
    (2*k/3-2*nu*a)+(2*k/3-2*nu*b)+(2*k/3-2*nu*c) = 2*k := by
  have h := congrArg (fun t : ℝ => nu*t) htrace
  nlinarith only [h]

theorem incompressible_production_nonnegative (nu a b c : ℝ)
    (hnu : 0 ≤ nu) : 0 ≤ 2*nu*(a^2+b^2+c^2) := by
  positivity

/-- Admissible scalar inputs k=1, omega=1, F2=0, a1=31/100
produce nu=1 in the existing scalar SST formula, even for
principal strain (2,-1,-1). This is a closure-domain example,
not evidence that F2=0 occurs at this strain in a solved flow. -/
theorem sst_scalar_counterexample :
    let nu : ℝ := ((31/100 : ℝ)*1) /
      max ((31/100 : ℝ)*1) (Real.sqrt 12 * 0)
    2*(1 : ℝ)/3 - 2*nu*2 < 0 := by
  norm_num

/-- Removing the mean principal strain gives a trace-free triple. -/
theorem deviatoric_trace (a b c : ℝ) :
    (a-(a+b+c)/3)+(b-(a+b+c)/3)+(c-(a+b+c)/3) = 0 := by
  ring

/-- Exact Frobenius energy decomposition in principal coordinates. -/
theorem deviatoric_energy (a b c : ℝ) :
    (a-(a+b+c)/3)^2+(b-(a+b+c)/3)^2+(c-(a+b+c)/3)^2 =
      a^2+b^2+c^2-(a+b+c)^2/3 := by
  ring

theorem deviatoric_energy_le (a b c : ℝ) :
    (a-(a+b+c)/3)^2+(b-(a+b+c)/3)^2+(c-(a+b+c)/3)^2 ≤
      a^2+b^2+c^2 := by
  rw [deviatoric_energy]
  nlinarith [sq_nonneg (a+b+c)]

/-- A cap based on the full strain energy is sufficient for the
deviatoric closure even when the discrete trace is nonzero. -/
theorem full_energy_cap_deviatoric_psd (k nu a b c x y z : ℝ)
    (hk : 0 ≤ k) (hnu : 0 ≤ nu)
    (hcap : 6*nu^2*(a^2+b^2+c^2) ≤ k^2) :
    0 ≤ (2*k/3-2*nu*(a-(a+b+c)/3))*x^2 +
        (2*k/3-2*nu*(b-(a+b+c)/3))*y^2 +
        (2*k/3-2*nu*(c-(a+b+c)/3))*z^2 := by
  apply invariant_cap_principal_psd _ _ _ _ _ _ _ _ hk hnu
    (deviatoric_trace a b c)
  exact le_trans (mul_le_mul_of_nonneg_left (deviatoric_energy_le a b c)
    (by positivity)) hcap

/-- Squared cap expressed using a nonnegative strain magnitude. -/
theorem magnitude_cap_squared (k nu m : ℝ)
    (hk : 0 ≤ k) (hnu : 0 ≤ nu) (hm : 0 ≤ m)
    (h : nu * m ≤ k) : nu^2 * m^2 ≤ k^2 := by
  have hp : 0 ≤ nu * m := mul_nonneg hnu hm
  have hh := mul_le_mul h h hp hk
  nlinarith only [hh]

/-- The limiter is inactive exactly when the original viscosity is
below the cap; no division is needed in this algebraic contract. -/
theorem cap_inactive_iff (nu cap : ℝ) :
    min nu cap = nu ↔ nu ≤ cap := by
  constructor
  · intro h
    calc
      nu = min nu cap := h.symm
      _ ≤ cap := min_le_right _ _
  · exact min_eq_left

theorem cap_nonnegative (nu cap : ℝ)
    (hnu : 0 ≤ nu) (hc : 0 ≤ cap) :
    0 ≤ min nu cap := le_min hnu hc

/-- Zero turbulent kinetic energy forces zero viscosity for
strictly positive strain energy under the squared contract. -/
theorem zero_k_cap (nu e : ℝ) (he : 0 < e)
    (h : 6 * nu^2 * e ≤ 0) : nu = 0 := by
  by_contra hn
  have hs : 0 < nu^2 := sq_pos_of_ne_zero hn
  have hp : 0 < 6 * nu^2 * e := mul_pos (mul_pos (by norm_num) hs) he
  exact (not_lt_of_ge h) hp

/-- Coordinate-free quadratic-form bridge for a stress represented as
Q diag(r) Qᵀ. Positivity needs no orthogonality assumption on Q;
orthogonality is needed separately to identify its eigenvalues. -/
theorem congruence_psd (r s t x y z u v w a b c d e f : ℝ)
    (hr : 0 ≤ r) (hs : 0 ≤ s) (ht : 0 ≤ t) :
    0 ≤ r*(u*x+v*y+w*z)^2 + s*(a*x+b*y+c*z)^2 +
      t*(d*x+e*y+f*z)^2 := by
  exact add_nonneg
    (add_nonneg (mul_nonneg hr (sq_nonneg _)) (mul_nonneg hs (sq_nonneg _)))
    (mul_nonneg ht (sq_nonneg _))

/-- The trace of Q diag(r) Qᵀ is invariant when the columns of Q
have unit norm. Mutual orthogonality is not needed for this identity. -/
theorem congruence_trace (r s t u v w a b c d e f : ℝ)
    (h1 : u^2+v^2+w^2 = 1) (h2 : a^2+b^2+c^2 = 1)
    (h3 : d^2+e^2+f^2 = 1) :
    r*u^2+s*a^2+t*d^2 + (r*v^2+s*b^2+t*e^2) +
      (r*w^2+s*c^2+t*f^2) = r+s+t := by
  calc
    _ = r*(u^2+v^2+w^2)+s*(a^2+b^2+c^2)+t*(d^2+e^2+f^2) := by ring
    _ = _ := by rw [h1, h2, h3]; ring

/-- Direct Cartesian Frobenius decomposition for a symmetric tensor.
Off-diagonal entries occur twice in the contraction. -/
theorem symmetric_deviatoric_energy (a b c d e f : ℝ) :
    (a-(a+b+c)/3)^2+(b-(a+b+c)/3)^2+(c-(a+b+c)/3)^2+
      2*(d^2+e^2+f^2) =
    a^2+b^2+c^2+2*(d^2+e^2+f^2)-(a+b+c)^2/3 := by
  ring

/-- The Cartesian deviatoric contraction is unchanged by an isotropic shift. -/
theorem deviatoric_shift (a b c t : ℝ) :
    (a+t)-(a+t+b+t+c+t)/3 = a-(a+b+c)/3 := by
  ring

/-- The sufficient cap is sharp on axisymmetric extension (2s,-s,-s).
A viscosity above the cap gives a negative normal stress. -/
theorem cap_sharp_axisymmetric (k nu s : ℝ)
    (h : k < 6*nu*s) : 2*k/3-4*nu*s < 0 := by
  linarith


namespace Cartesian

def energy (a b c d e f : ℝ) : ℝ :=
  a^2+b^2+c^2+2*(d^2+e^2+f^2)

def normSq (x y z : ℝ) : ℝ := x^2+y^2+z^2

def quadratic (a b c d e f x y z : ℝ) : ℝ :=
  a*x^2+b*y^2+c*z^2+2*(d*x*y+e*x*z+f*y*z)

/-- Weighted Lagrange identity, with positive weights (3,1,12,12,12).
This is a finite sum of squares; no spectral assumption is used. -/
private theorem weighted_gap (a b c d e u v w x y : ℝ) :
    0 ≤ (3*a^2+b^2+12*(c^2+d^2+e^2))*
        (3*u^2+v^2+12*(w^2+x^2+y^2)) -
        (3*a*u+b*v+12*(c*w+d*x+e*y))^2 := by
  calc
    0 ≤ 3*(a*v-b*u)^2 +
        36*((a*w-c*u)^2+(a*x-d*u)^2+(a*y-e*u)^2) +
        12*((b*w-c*v)^2+(b*x-d*v)^2+(b*y-e*v)^2) +
        144*((c*x-d*w)^2+(c*y-e*w)^2+(d*y-e*x)^2) := by positivity
    _ = _ := by ring

/-- Sharp bound for every Cartesian direction, with all three
off-diagonal components. The diagonal entries must sum to zero. -/
theorem traceless_quadratic_bound (a b c d e f x y z : ℝ)
    (ht : a+b+c = 0) :
    3 * quadratic a b c d e f x y z ^ 2 ≤
      2 * energy a b c d e f * normSq x y z ^ 2 := by
  have hc : c = -a-b := by linarith
  have h : 0 ≤ 12*(2*energy a b c d e f * normSq x y z ^ 2 -
      3*quadratic a b c d e f x y z ^ 2) := by
    calc
      0 ≤ (3*(a-b)^2+(a+b-2*c)^2+12*(d^2+e^2+f^2))*
          (3*(x^2-y^2)^2+(x^2+y^2-2*z^2)^2+
            12*((x*y)^2+(x*z)^2+(y*z)^2)) -
          (3*(a-b)*(x^2-y^2)+(a+b-2*c)*(x^2+y^2-2*z^2)+
            12*(d*(x*y)+e*(x*z)+f*(y*z)))^2 :=
        weighted_gap (a-b) (a+b-2*c) d e f
          (x^2-y^2) (x^2+y^2-2*z^2) (x*y) (x*z) (y*z)
      _ = _ := by rw [hc]; unfold energy normSq quadratic; ring
  nlinarith only [h]

/-- The invariant cap guarantees PSD in arbitrary Cartesian
coordinates, not just in a supplied principal frame. -/
theorem traceless_stress_psd (k nu a b c d e f x y z : ℝ)
    (hk : 0 ≤ k) (hnu : 0 ≤ nu) (ht : a+b+c = 0)
    (hcap : 6*nu^2*energy a b c d e f ≤ k^2) :
    0 ≤ 2*k/3*normSq x y z - 2*nu*quadratic a b c d e f x y z := by
  have hb := traceless_quadratic_bound a b c d e f x y z ht
  have h1 := mul_le_mul_of_nonneg_left hb (sq_nonneg nu)
  have h2 := mul_le_mul_of_nonneg_right hcap (sq_nonneg (normSq x y z))
  have hs : (3*nu*quadratic a b c d e f x y z)^2 ≤
      (k*normSq x y z)^2 := by nlinarith only [h1,h2]
  have hn : 0 ≤ normSq x y z := by unfold normSq; positivity
  have hkn := mul_nonneg hk hn
  by_contra hneg
  have hgt : k*normSq x y z < 3*nu*quadratic a b c d e f x y z := by
    nlinarith only [hneg]
  have hp : 0 < 3*nu*quadratic a b c d e f x y z + k*normSq x y z := by
    linarith only [hgt,hkn]
  have hprod := mul_pos (sub_pos.mpr hgt) hp
  nlinarith only [hprod,hs]

/-- The full strain invariant used by the SST magnitude is sufficient
when the stress uses the deviatoric strain, even for nonzero trace. -/
theorem full_energy_deviatoric_stress_psd (k nu a b c d e f x y z : ℝ)
    (hk : 0 ≤ k) (hnu : 0 ≤ nu)
    (hcap : 6*nu^2*energy a b c d e f ≤ k^2) :
    0 ≤ 2*k/3*normSq x y z -
      2*nu*quadratic (a-(a+b+c)/3) (b-(a+b+c)/3) (c-(a+b+c)/3)
        d e f x y z := by
  have he : energy (a-(a+b+c)/3) (b-(a+b+c)/3) (c-(a+b+c)/3) d e f ≤
      energy a b c d e f := by
    unfold energy
    rw [symmetric_deviatoric_energy]
    nlinarith [sq_nonneg (a+b+c)]
  apply traceless_stress_psd _ _ _ _ _ _ _ _ _ _ _ hk hnu
    (deviatoric_trace a b c)
  exact le_trans (mul_le_mul_of_nonneg_left he (by positivity)) hcap

/-- The sufficient norm bound is attained by the deviatoric part of
the rank-one tensor xx^T, for every direction including zero. -/
theorem rank_one_sharp (x y z : ℝ) :
    3 * quadratic (x^2-normSq x y z/3) (y^2-normSq x y z/3)
      (z^2-normSq x y z/3) (x*y) (x*z) (y*z) x y z ^ 2 =
    2 * energy (x^2-normSq x y z/3) (y^2-normSq x y z/3)
      (z^2-normSq x y z/3) (x*y) (x*z) (y*z) * normSq x y z ^ 2 := by
  unfold quadratic energy normSq
  ring

end Cartesian

end CFDX.Turbulence
