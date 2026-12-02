import Mathlib
import CFDX.FiniteVolume.Conservation
import CFDX.FiniteVolume.TwoPointLaplacian

/-!
# Discrete integration by parts for the cell divergence

The divergence implemented by CFDX on face fluxes is the cell balance
\`cellFluxBalance\` (owner +1, internal neighbour -1). This module proves
the exact discrete integration-by-parts identity that the
\`OwnerNeighbourTopology\` incidence justifies, with the boundary term
explicit:

- \`cellFluxBalance_pairing\` : the divergence pairing equals the face sum
  of the flux times the incidence-weighted cell field (owner difference on
  internal faces, owner value on boundary faces) -- the adjointness of the
  incidence matrix and its transpose for the plain Euclidean pairings;
- \`cellFluxBalance_pairing_split\` : the same identity with the boundary
  term isolated;
- \`cellFluxBalance_pairing_internal\` : for a face field vanishing on the
  boundary, the pure adjoint relation with the owner-to-neighbour
  differences.

Faithfulness note (per the Stage 3 audit): the production Gauss gradient
does NOT use the incidence transpose -- it uses face interpolation of cell
gradients. This identity therefore does not prove adjointness of the
production gradient/divergence pair; it isolates exactly the boundary term
and the internal pairing that any such adjointness statement must extend.
-/

namespace CFDX.FiniteVolume

variable {Cell Face : Type*} [Fintype Cell] [Fintype Face]

/-- Boundary version: pairing a field with the incidence of a boundary face
returns the owner value only (a boundary face has no neighbour). -/
theorem sum_weighted_incidence_boundary
    (topology : OwnerNeighbourTopology Cell Face) (φ : Cell → ℝ)
    {f : Face} (hf : f ∉ topology.internalFaces) :
    ∑ c : Cell, φ c * ownerNeighbourIncidence topology c f
      = φ (topology.owner f) := by
  classical
  have hnone := topology.boundary_face_has_no_neighbour f hf
  have howner :
      ∑ c : Cell, φ c *
        (if topology.owner f = c then (1 : ℝ) else 0) =
        φ (topology.owner f) := by simp
  have hneigh :
      ∑ c : Cell, φ c *
        (if topology.neighbour f = some c then (-1 : ℝ) else 0) = 0 := by
    rw [hnone]
    simp
  calc
    (∑ c : Cell, φ c * ownerNeighbourIncidence topology c f) =
        (∑ c : Cell, φ c *
          (if topology.owner f = c then (1 : ℝ) else 0)) +
        (∑ c : Cell, φ c *
          (if topology.neighbour f = some c then (-1 : ℝ) else 0)) := by
      simp [ownerNeighbourIncidence, mul_add, Finset.sum_add_distrib]
    _ = φ (topology.owner f) := by rw [howner, hneigh]; ring

/-- Discrete integration by parts (universal form): the cell-divergence
pairing equals the face sum of the flux times the incidence-weighted cell
field. This is the exact adjointness of the incidence matrix and its
transpose for the plain Euclidean pairings on faces and cells. -/
theorem cellFluxBalance_pairing
    (topology : OwnerNeighbourTopology Cell Face) [DecidableEq Face]
    (q : Face → ℝ)
    (φ : Cell → ℝ) :
    ∑ c : Cell, cellFluxBalance topology q c * φ c
      = ∑ f : Face, q f * (if f ∈ topology.internalFaces then
          φ (topology.owner f) - φ (someNeighbour topology f)
        else φ (topology.owner f)) := by
  classical
  unfold cellFluxBalance
  calc
    (∑ c : Cell, (∑ f : Face,
        ownerNeighbourIncidence topology c f * q f) * φ c) =
      ∑ c : Cell, ∑ f : Face,
        q f * (φ c * ownerNeighbourIncidence topology c f) := by
      apply Finset.sum_congr rfl
      intro c hc
      rw [Finset.sum_mul]
      apply Finset.sum_congr rfl
      intro f hf
      ring
    _ = ∑ f : Face, ∑ c : Cell,
        q f * (φ c * ownerNeighbourIncidence topology c f) := by
      rw [Finset.sum_comm]
    _ = ∑ f : Face, q f *
        (∑ c : Cell, φ c * ownerNeighbourIncidence topology c f) := by
      apply Finset.sum_congr rfl
      intro f hf
      rw [← Finset.mul_sum]
    _ = ∑ f : Face, q f *
        (if f ∈ topology.internalFaces then
          φ (topology.owner f) - φ (someNeighbour topology f)
        else φ (topology.owner f)) := by
      apply Finset.sum_congr rfl
      intro f hf
      by_cases hInternal : f ∈ topology.internalFaces
      · rw [if_pos hInternal, sum_weighted_incidence topology φ hInternal]
      · rw [if_neg hInternal, sum_weighted_incidence_boundary topology φ hInternal]

/-- Discrete integration by parts with the boundary term explicit: internal
faces pair the flux with the owner-to-neighbour difference of the cell
field; boundary faces pair it with the owner value alone. -/
theorem cellFluxBalance_pairing_split
    (topology : OwnerNeighbourTopology Cell Face) [DecidableEq Face]
    (q : Face → ℝ)
    (φ : Cell → ℝ) :
    ∑ c : Cell, cellFluxBalance topology q c * φ c
      = (∑ f ∈ topology.internalFaces,
            q f * (φ (topology.owner f) - φ (someNeighbour topology f)))
        + (∑ f ∈ topology.internalFacesᶜ,
            q f * φ (topology.owner f)) := by
  classical
  rw [cellFluxBalance_pairing]
  rw [← Finset.sum_add_sum_compl topology.internalFaces
        (fun f => q f * (if f ∈ topology.internalFaces then
            φ (topology.owner f) - φ (someNeighbour topology f)
          else φ (topology.owner f)))]
  have h1 : ∑ f ∈ topology.internalFaces,
      q f * (if f ∈ topology.internalFaces then
          φ (topology.owner f) - φ (someNeighbour topology f)
        else φ (topology.owner f))
    = ∑ f ∈ topology.internalFaces,
        q f * (φ (topology.owner f) - φ (someNeighbour topology f)) :=
    Finset.sum_congr rfl (fun f hf => by rw [if_pos hf])
  have h2 : ∑ f ∈ topology.internalFacesᶜ,
      q f * (if f ∈ topology.internalFaces then
          φ (topology.owner f) - φ (someNeighbour topology f)
        else φ (topology.owner f))
    = ∑ f ∈ topology.internalFacesᶜ, q f * φ (topology.owner f) :=
    Finset.sum_congr rfl (fun f hf => by
      have hfnot : f ∉ topology.internalFaces := by simpa using hf
      rw [if_neg hfnot])
  rw [h1, h2]

/-- For a face field vanishing on the boundary, the divergence pairing is
exactly the flux/difference pairing over internal faces. -/
theorem cellFluxBalance_pairing_internal
    (topology : OwnerNeighbourTopology Cell Face)
    (q : Face → ℝ) (hq : ∀ f ∉ topology.internalFaces, q f = 0)
    (φ : Cell → ℝ) :
    ∑ c : Cell, cellFluxBalance topology q c * φ c
      = ∑ f ∈ topology.internalFaces,
          q f * (φ (topology.owner f) - φ (someNeighbour topology f)) := by
  classical
  rw [cellFluxBalance_pairing_split]
  have hboundary :
      ∑ f ∈ topology.internalFacesᶜ, q f * φ (topology.owner f) = 0 := by
    apply Finset.sum_eq_zero
    intro f hf
    have hfnot : f ∉ topology.internalFaces := by simpa using hf
    rw [hq f hfnot, zero_mul]
  rw [hboundary]
  ring

end CFDX.FiniteVolume
