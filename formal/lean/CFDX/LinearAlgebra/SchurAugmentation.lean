import Mathlib

/-!
# Conditional pressure-block row elimination

This module formalizes the exact algebraic row operation used by the
C-aware Schur construction. It assumes an explicit factorization
C = L ∘ G. It does not prove that such an L exists for a given CFDX
Rhie-Chow operator, that L is sparse, or that the transformed momentum
block is symmetric, positive definite, or well conditioned.
-/

namespace CFDX.LinearAlgebra

variable {U V P : Type*}
  [AddCommGroup U] [Module ℝ U]
  [AddCommGroup V] [Module ℝ V]
  [AddCommGroup P] [Module ℝ P]

/-! ## General momentum-row addition

The following equivalence is independent of any factorization of `C` and
does not require the pressure block, the momentum block, or the Schur
complement to be invertible. Taking `M = γ H W⁻¹` gives the exact
augmented-Lagrangian row operation used by the numerical prototype. -/

/-- Adding an arbitrary linear image of the continuity equation to the
momentum equation preserves the exact solution set, provided the same image
of the pressure RHS is added to the momentum RHS. The retained continuity
equation makes the row operation invertible, with inverse obtained by
subtracting the same image. -/
theorem momentum_row_add_equiv
    (A : U →ₗ[ℝ] V) (G : P →ₗ[ℝ] V)
    (D : U →ₗ[ℝ] P) (C : P →ₗ[ℝ] P)
    (M : P →ₗ[ℝ] V) (u : U) (p : P)
    (f : V) (g : P) :
    (A u + G p = f ∧ D u + C p = g) ↔
      (A u + G p + M (D u + C p) = f + M g ∧
        D u + C p = g) := by
  constructor
  · rintro ⟨h_momentum, h_continuity⟩
    constructor
    · rw [h_momentum, h_continuity]
    · exact h_continuity
  · rintro ⟨h_augmented_momentum, h_continuity⟩
    constructor
    · calc
        A u + G p = (A u + G p + M (D u + C p)) - M g := by
          rw [h_continuity]
          abel
        _ = (f + M g) - M g := by rw [h_augmented_momentum]
        _ = f := by abel
    · exact h_continuity

/-- The continuity operator after eliminating the pressure block by
    subtracting L times the momentum row. -/
def schurEliminatedD
    (A : U →ₗ[ℝ] V) (D : U →ₗ[ℝ] P)
    (L : V →ₗ[ℝ] P) : U →ₗ[ℝ] P :=
  D - L.comp A

/-- If C factors as L ∘ G, subtracting L times the momentum equation
    from the continuity equation removes C exactly and replaces D by
    D - L ∘ A. This is an identity of row operators, not an approximation. -/
theorem pressure_block_row_elimination
    (A : U →ₗ[ℝ] V) (G : P →ₗ[ℝ] V)
    (D : U →ₗ[ℝ] P) (C : P →ₗ[ℝ] P)
    (L : V →ₗ[ℝ] P)
    (hC : C = L.comp G) (u : U) (p : P) :
    D u + C p - L (A u + G p) =
      schurEliminatedD A D L u := by
  rw [hC]
  simp only [LinearMap.comp_apply, map_add, schurEliminatedD,
    LinearMap.sub_apply]
  abel

/-- The complete block residual after the lower-row operation. The
    right-hand side must undergo the same operation: (f,g) becomes
    (f,g-L f). -/
def pressureBlockRowElimination
    (A : U →ₗ[ℝ] V) (G : P →ₗ[ℝ] V)
    (D : U →ₗ[ℝ] P) (C : P →ₗ[ℝ] P)
    (L : V →ₗ[ℝ] P) (u : U) (p : P) : V × P :=
  (A u + G p, D u + C p - L (A u + G p))

/-- The transformed block residual has zero pressure-pressure block
    and the exact eliminated continuity operator. -/
theorem pressure_block_row_elimination_eq
    (A : U →ₗ[ℝ] V) (G : P →ₗ[ℝ] V)
    (D : U →ₗ[ℝ] P) (C : P →ₗ[ℝ] P)
    (L : V →ₗ[ℝ] P)
    (hC : C = L.comp G) (u : U) (p : P) :
    pressureBlockRowElimination A G D C L u p =
      (A u + G p, schurEliminatedD A D L u) := by
  rw [pressureBlockRowElimination,
    pressure_block_row_elimination A G D C L hC u p]


/-- The lower-row elimination is an equivalence of block systems, provided
    the right-hand side is transformed by the same row operation. In
    particular, this theorem does not merely identify the transformed
    operator: it proves preservation of the solution set for arbitrary
    right-hand sides f and g, under the explicit factorization C = L ∘ G. -/
theorem pressure_block_row_elimination_equiv
    (A : U →ₗ[ℝ] V) (G : P →ₗ[ℝ] V)
    (D : U →ₗ[ℝ] P) (C : P →ₗ[ℝ] P)
    (L : V →ₗ[ℝ] P)
    (hC : C = L.comp G) (u : U) (p : P)
    (f : V) (g : P) :
    (A u + G p = f ∧ D u + C p = g) ↔
      (A u + G p = f ∧
        schurEliminatedD A D L u = g - L f) := by
  constructor
  · rintro ⟨h_momentum, h_continuity⟩
    refine ⟨h_momentum, ?_⟩
    have h_elimination :=
      pressure_block_row_elimination A G D C L hC u p
    rw [h_momentum, h_continuity] at h_elimination
    exact h_elimination.symm
  · rintro ⟨h_momentum, h_transformed_continuity⟩
    refine ⟨h_momentum, ?_⟩
    have h_elimination :=
      pressure_block_row_elimination A G D C L hC u p
    rw [h_momentum] at h_elimination
    calc
      D u + C p = (D u + C p - L f) + L f := by abel
      _ = (g - L f) + L f := by
        rw [h_elimination, h_transformed_continuity]
      _ = g := by abel


/-- The residual continuity operator after eliminating the factorizable
    pressure coupling while retaining an explicit boundary/remainder block B. -/
def schurBoundaryEliminatedResidual
    (A : U →ₗ[ℝ] V) (D : U →ₗ[ℝ] P)
    (L : V →ₗ[ℝ] P) (B : P →ₗ[ℝ] P)
    (u : U) (p : P) : P :=
  schurEliminatedD A D L u + B p

/-- Boundary-aware row elimination. If C = L ∘ G + B, subtracting L
    times the momentum row removes only the factorized part of C and
    leaves B p explicitly. This is the exact algebraic form needed when
    a fixed-pressure boundary anchor prevents C = L ∘ G. -/
theorem pressure_block_row_elimination_with_boundary
    (A : U →ₗ[ℝ] V) (G : P →ₗ[ℝ] V)
    (D : U →ₗ[ℝ] P) (C : P →ₗ[ℝ] P)
    (L : V →ₗ[ℝ] P) (B : P →ₗ[ℝ] P)
    (hC : C = L.comp G + B) (u : U) (p : P) :
    D u + C p - L (A u + G p) =
      schurBoundaryEliminatedResidual A D L B u p := by
  rw [hC]
  simp only [LinearMap.add_apply, LinearMap.comp_apply, map_add,
    schurBoundaryEliminatedResidual, schurEliminatedD,
    LinearMap.sub_apply]
  abel

/-- The boundary-aware row operation preserves the solution set when the
    RHS is transformed consistently. Unlike the zero-C theorem, it retains
    the boundary/remainder contribution B p in the transformed continuity
    equation. -/
theorem pressure_block_row_elimination_with_boundary_equiv
    (A : U →ₗ[ℝ] V) (G : P →ₗ[ℝ] V)
    (D : U →ₗ[ℝ] P) (C : P →ₗ[ℝ] P)
    (L : V →ₗ[ℝ] P) (B : P →ₗ[ℝ] P)
    (hC : C = L.comp G + B) (u : U) (p : P)
    (f : V) (g : P) :
    (A u + G p = f ∧ D u + C p = g) ↔
      (A u + G p = f ∧
        schurBoundaryEliminatedResidual A D L B u p = g - L f) := by
  constructor
  · rintro ⟨h_momentum, h_continuity⟩
    refine ⟨h_momentum, ?_⟩
    have h_elimination :=
      pressure_block_row_elimination_with_boundary
        A G D C L B hC u p
    rw [h_momentum, h_continuity] at h_elimination
    exact h_elimination.symm
  · rintro ⟨h_momentum, h_transformed_continuity⟩
    refine ⟨h_momentum, ?_⟩
    have h_elimination :=
      pressure_block_row_elimination_with_boundary
        A G D C L B hC u p
    rw [h_momentum] at h_elimination
    calc
      D u + C p = (D u + C p - L f) + L f := by abel
      _ = (g - L f) + L f := by
        rw [h_elimination, h_transformed_continuity]
      _ = g := by abel


/-!
## Two-sided Woodbury inverse and general C-aware Schur update

The augmentation and its inverse candidate are defined for distinct
velocity-domain, velocity-range and pressure spaces. The two-sided theorem
below proves the Woodbury identity from explicit two-sided inverse laws for
A, W and T. It assumes no symmetry, positive-definiteness, or invertibility
of the unaugmented Schur operator. The remaining inverse hypotheses must be
established for a concrete discretization before interpreting the formula
as an inverse of assembled CFD operators.
-/

/-- Momentum operator augmented by `γ H W⁻¹ D`. -/
def augmentedMomentum
    (A : U →ₗ[ℝ] V) (H : P →ₗ[ℝ] V) (D : U →ₗ[ℝ] P)
    (Winv : P →ₗ[ℝ] P) (γ : ℝ) : U →ₗ[ℝ] V :=
  A + γ • H.comp (Winv.comp D)

/-- Woodbury candidate for the inverse of the augmented momentum operator. -/
def woodburyMomentumInverseCandidate
    (Ainv : V →ₗ[ℝ] U) (H : P →ₗ[ℝ] V) (D : U →ₗ[ℝ] P)
    (Tinv : P →ₗ[ℝ] P) : V →ₗ[ℝ] U :=
  Ainv - Ainv.comp (H.comp (Tinv.comp (D.comp Ainv)))

/-- Left resolvent factor in the proof of the Woodbury identity. -/
theorem woodbury_left_resolvent_factor
    (W Winv R T Tinv : P →ₗ[ℝ] P) (γ : ℝ) (hγ : γ ≠ 0)
    (hWW : Winv.comp W = LinearMap.id)
    (hT : T = γ⁻¹ • W + R)
    (hTT : T.comp Tinv = LinearMap.id) :
    γ • Winv - Tinv - γ • Winv.comp (R.comp Tinv) = 0 := by
  have hmul : (γ • Winv).comp T = LinearMap.id + γ • Winv.comp R := by
    rw [hT]
    ext p
    simp only [LinearMap.comp_apply, LinearMap.smul_apply, LinearMap.add_apply,
      LinearMap.map_add, LinearMap.map_smul, LinearMap.id_apply]
    rw [smul_smul, mul_inv_cancel₀ hγ, one_smul]
    have hp := congrArg (fun f : P →ₗ[ℝ] P => f p) hWW
    have hp' : Winv (W p) = p := by
      simpa only [LinearMap.comp_apply, LinearMap.id_apply] using hp
    rw [hp']
  have hmul' : (γ • Winv).comp (T.comp Tinv) =
      (LinearMap.id + γ • Winv.comp R).comp Tinv := by
    rw [← LinearMap.comp_assoc, hmul]
  rw [hTT] at hmul'
  rw [LinearMap.add_comp, LinearMap.id_comp] at hmul'
  have hmul'' : γ • Winv = Tinv + γ • Winv.comp (R.comp Tinv) := by
    simpa only [LinearMap.comp_id, LinearMap.comp_assoc] using hmul'
  rw [hmul'']
  abel

/-- Right resolvent factor in the proof of the Woodbury identity. -/
theorem woodbury_right_resolvent_factor
    (W Winv R T Tinv : P →ₗ[ℝ] P) (γ : ℝ) (hγ : γ ≠ 0)
    (hWW : W.comp Winv = LinearMap.id)
    (hT : T = γ⁻¹ • W + R)
    (hTT : Tinv.comp T = LinearMap.id) :
    γ • Winv - Tinv - γ • Tinv.comp (R.comp Winv) = 0 := by
  have hmul : T.comp (γ • Winv) = LinearMap.id + γ • R.comp Winv := by
    rw [hT]
    ext p
    simp only [LinearMap.comp_apply, LinearMap.smul_apply, LinearMap.add_apply,
      LinearMap.map_add, LinearMap.map_smul, LinearMap.id_apply]
    rw [smul_smul, inv_mul_cancel₀ hγ, one_smul]
    have hp := congrArg (fun f : P →ₗ[ℝ] P => f p) hWW
    have hp' : W (Winv p) = p := by
      simpa only [LinearMap.comp_apply, LinearMap.id_apply] using hp
    rw [hp']
  have hmul' : Tinv.comp (T.comp (γ • Winv)) =
      Tinv.comp (LinearMap.id + γ • R.comp Winv) := by rw [hmul]
  rw [← LinearMap.comp_assoc, hTT] at hmul'
  rw [LinearMap.comp_add, LinearMap.comp_id] at hmul'
  have hmul'' : γ • Winv = Tinv + γ • Tinv.comp (R.comp Winv) := by
    ext p
    have hp := congrArg (fun f : P →ₗ[ℝ] P => f p) hmul'
    simpa only [LinearMap.id_comp, LinearMap.comp_apply, LinearMap.id_apply,
      LinearMap.add_apply, LinearMap.smul_apply, LinearMap.map_smul] using hp
  rw [hmul'']
  abel

/-- The Woodbury formula is a genuine two-sided inverse identity under
explicit two-sided inverse laws for A, W, and T. Here
`T = γ⁻¹ W + D A⁻¹ H`; no adjoint relation between D and H is assumed. -/
theorem woodbury_augmented_momentum_inverse
    (A : U →ₗ[ℝ] V) (Ainv : V →ₗ[ℝ] U)
    (D : U →ₗ[ℝ] P) (H : P →ₗ[ℝ] V)
    (W Winv T Tinv : P →ₗ[ℝ] P) (γ : ℝ) (hγ : γ ≠ 0)
    (hAA : Ainv.comp A = LinearMap.id)
    (hAA' : A.comp Ainv = LinearMap.id)
    (hWW : Winv.comp W = LinearMap.id)
    (hWW' : W.comp Winv = LinearMap.id)
    (hT : T = γ⁻¹ • W + D.comp (Ainv.comp H))
    (hTT : Tinv.comp T = LinearMap.id)
    (hTT' : T.comp Tinv = LinearMap.id) :
    (woodburyMomentumInverseCandidate Ainv H D Tinv).comp
        (augmentedMomentum A H D Winv γ) = LinearMap.id ∧
      (augmentedMomentum A H D Winv γ).comp
        (woodburyMomentumInverseCandidate Ainv H D Tinv) = LinearMap.id := by
  let R : P →ₗ[ℝ] P := D.comp (Ainv.comp H)
  have hfacL := woodbury_left_resolvent_factor W Winv R T Tinv γ hγ hWW hT hTT'
  have hfacR := woodbury_right_resolvent_factor W Winv R T Tinv γ hγ hWW' hT hTT
  constructor
  · ext x
    simp only [woodburyMomentumInverseCandidate, augmentedMomentum,
      LinearMap.sub_apply, LinearMap.add_apply, LinearMap.smul_apply,
      LinearMap.comp_apply, LinearMap.map_sub, LinearMap.map_add,
      LinearMap.map_smul]
    have hAAx : Ainv (A x) = x := by
      have hp := congrArg (fun f : U →ₗ[ℝ] U => f x) hAA
      simpa only [LinearMap.comp_apply, LinearMap.id_apply] using hp
    rw [hAAx]
    have hf := congrArg (fun f : P →ₗ[ℝ] P => f (D x)) hfacR
    simp only [LinearMap.sub_apply, LinearMap.comp_apply,
      LinearMap.smul_apply] at hf
    simp only [LinearMap.zero_apply] at hf
    have hAct := congrArg (fun p : P => Ainv (H p)) hf
    simp only [LinearMap.map_sub, LinearMap.map_smul,
      LinearMap.map_zero] at hAct
    simp only [R, LinearMap.comp_apply] at hAct
    rw [LinearMap.id_apply]
    calc
      x - Ainv (H (Tinv (D x))) +
          (γ • Ainv (H (Winv (D x))) -
            γ • Ainv (H (Tinv (D (Ainv (H (Winv (D x)))))))) =
          x + γ • Ainv (H (Winv (D x))) - Ainv (H (Tinv (D x))) -
            γ • Ainv (H (Tinv (D (Ainv (H (Winv (D x))))))) := by abel
      _ = x + (γ • Ainv (H (Winv (D x))) - Ainv (H (Tinv (D x))) -
          γ • Ainv (H (Tinv (D (Ainv (H (Winv (D x)))))))) := by abel
      _ = x + 0 := by rw [hAct]
      _ = x := by simp
  · ext y
    simp only [woodburyMomentumInverseCandidate, augmentedMomentum,
      LinearMap.sub_apply, LinearMap.add_apply, LinearMap.smul_apply,
      LinearMap.comp_apply, LinearMap.map_sub, LinearMap.map_add,
      LinearMap.map_smul]
    have hAAy : A (Ainv y) = y := by
      have hp := congrArg (fun f : V →ₗ[ℝ] V => f y) hAA'
      simpa only [LinearMap.comp_apply, LinearMap.id_apply] using hp
    have hAAall : ∀ v : V, A (Ainv v) = v := by
      intro v
      have hp := congrArg (fun f : V →ₗ[ℝ] V => f v) hAA'
      simpa only [LinearMap.comp_apply, LinearMap.id_apply] using hp
    rw [hAAy]
    let p : P := D (Ainv y)
    have hAAinner : A (Ainv (H (Tinv p))) = H (Tinv p) := hAAall _
    rw [hAAinner]
    have hf := congrArg (fun f : P →ₗ[ℝ] P => f p) hfacL
    simp only [LinearMap.sub_apply, LinearMap.comp_apply,
      LinearMap.smul_apply] at hf
    simp only [LinearMap.zero_apply] at hf
    have hAct := congrArg (fun z : P => H z) hf
    simp only [LinearMap.map_sub, LinearMap.map_smul,
      LinearMap.map_zero] at hAct
    simp only [R, LinearMap.comp_apply] at hAct
    rw [LinearMap.id_apply]
    let a : V := H (Winv p)
    let b : V := H (Tinv p)
    let c : V := H (Winv (D (Ainv (H (Tinv p)))))
    change γ • a - b - γ • c = 0 at hAct
    change y + γ • a - (b + γ • c) = y
    calc
      y + γ • a - (b + γ • c) = y + γ • a - b - γ • c := by abel
      _ = y + (γ • a - b - γ • c) := by abel
      _ = y + 0 := by rw [hAct]
      _ = y := by simp

/-- The unaugmented Schur operator with an arbitrary pressure block C. -/
def generalSchur
    (Ainv : V →ₗ[ℝ] U) (D : U →ₗ[ℝ] P)
    (G : P →ₗ[ℝ] V) (C : P →ₗ[ℝ] P) : P →ₗ[ℝ] P :=
  C - D.comp (Ainv.comp G)

/-- The Schur factors appearing in the general C-aware Woodbury update. -/
def generalSchurR
    (Ainv : V →ₗ[ℝ] U) (D : U →ₗ[ℝ] P)
    (H : P →ₗ[ℝ] V) : P →ₗ[ℝ] P :=
  D.comp (Ainv.comp H)

/-- The right factor D A⁻¹ G in the C-aware Schur update. -/
def generalSchurX
    (Ainv : V →ₗ[ℝ] U) (D : U →ₗ[ℝ] P)
    (G : P →ₗ[ℝ] V) : P →ₗ[ℝ] P :=
  D.comp (Ainv.comp G)

/-- Exact C-aware Schur identity, conditional on the Woodbury formula for
    the augmented momentum inverse. H is the augmentation's right factor
    (Dᵀ in the usual grad-div case). No symmetry or invertibility of the
    unaugmented Schur operator is assumed. -/
theorem general_c_aware_schur_update
    (Ainv AaugInv : V →ₗ[ℝ] U)
    (D : U →ₗ[ℝ] P) (G : P →ₗ[ℝ] V)
    (H : P →ₗ[ℝ] V) (Tinv : P →ₗ[ℝ] P)
    (C : P →ₗ[ℝ] P)
    (hWoodbury :
      AaugInv =
        Ainv - Ainv.comp (H.comp (Tinv.comp (D.comp Ainv)))) :
    generalSchur AaugInv D G C =
      generalSchur Ainv D G C +
        (generalSchurR Ainv D H).comp
          (Tinv.comp (generalSchurX Ainv D G)) := by
  rw [generalSchur, generalSchur, hWoodbury,
    generalSchurR, generalSchurX]
  ext p
  simp only [LinearMap.sub_apply, LinearMap.add_apply,
    LinearMap.comp_apply, LinearMap.map_sub]
  module

/-- The C-aware Schur identity for the explicit Woodbury candidate. The
two-sided inverse theorem above supplies the inverse interpretation when
its hypotheses hold; this operator identity itself needs no Schur inverse. -/
theorem general_c_aware_schur_update_of_woodbury_candidate
    (Ainv : V →ₗ[ℝ] U) (D : U →ₗ[ℝ] P)
    (G H : P →ₗ[ℝ] V) (Tinv : P →ₗ[ℝ] P)
    (C : P →ₗ[ℝ] P) :
    generalSchur (woodburyMomentumInverseCandidate Ainv H D Tinv) D G C =
      generalSchur Ainv D G C +
        (generalSchurR Ainv D H).comp
          (Tinv.comp (generalSchurX Ainv D G)) := by
  exact general_c_aware_schur_update Ainv
    (woodburyMomentumInverseCandidate Ainv H D Tinv) D G H Tinv C rfl

end CFDX.LinearAlgebra
