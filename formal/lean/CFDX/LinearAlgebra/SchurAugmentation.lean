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
  simp [pressureBlockRowElimination,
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
  simp only [LinearMap.add_apply, LinearMap.comp_apply,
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
## General C-aware Schur update (conditional inverse identity)

The following theorem keeps the pressure block C arbitrary. It does not
assume C = L ∘ G and does not invert the unaugmented Schur operator.
The Woodbury inverse identity for the augmented momentum block is an
explicit hypothesis; proving that inverse identity from the definitions
of the augmentation is a separate lemma.
-/

/-- The unaugmented Schur operator with an arbitrary pressure block C. -/
def generalSchur
    (Ainv : V →ₗ[ℝ] U) (D : U →ₗ[ℝ] P)
    (G : P →ₗ[ℝ] V) (C : P →ₗ[ℝ] P) : P →ₗ[ℝ] P :=
  C - D.comp (Ainv.comp G)

/-- The Schur factors appearing in the general C-aware Woodbury update. -/
def generalSchurR
    (Ainv : V →ₗ[ℝ] U) (D : U →ₗ[ℝ] P)
    (H : P →ₗ[ℝ] U) : P →ₗ[ℝ] P :=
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
    (H : P →ₗ[ℝ] U) (Tinv : P →ₗ[ℝ] P)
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

end CFDX.LinearAlgebra
