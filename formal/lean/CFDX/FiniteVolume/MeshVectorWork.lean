import Mathlib
import CFDX.FiniteVolume.Conservation
import CFDX.FiniteVolume.VectorFaceWork

/-!
# Mesh-level vector face work on owner/neighbour topology

This module lifts vector traction work from one face to a finite
owner/neighbour mesh. Internal faces are paired with the owner-minus-neighbour
velocity jump; boundary faces retain owner velocity and are not given a
fictitious neighbour.

The theorem is conditional on the abstract finite topology. It does not
establish that arbitrary runtime C++ mesh storage satisfies this structure.
-/

namespace CFDX.FiniteVolume

/-- Integrated vector force assembled in a cell from the shared face
traction and owner/neighbour incidence. -/
noncomputable def cellVectorFaceForce
    {Cell Face : Type*} [Fintype Cell] [Fintype Face]
    (topology : OwnerNeighbourTopology Cell Face)
    (traction : Face → Fin 3 → ℝ) (cell : Cell) : Fin 3 → ℝ :=
  fun i => ∑ face : Face,
    ownerNeighbourIncidence topology cell face * traction face i

/-- Global cell-wise work of the assembled face-force field. -/
noncomputable def meshCellVectorWork
    {Cell Face : Type*} [Fintype Cell] [Fintype Face]
    (topology : OwnerNeighbourTopology Cell Face)
    (velocity : Cell → Fin 3 → ℝ)
    (traction : Face → Fin 3 → ℝ) : ℝ :=
  ∑ cell : Cell,
    dot3 (velocity cell) (cellVectorFaceForce topology traction cell)

/-- Per-volume vector force density reconstructed from integrated face
tractions. Cell volumes are kept explicit to prevent confusing an integrated
force (N) with a force density (N/m^3). -/
noncomputable def cellVectorFaceForceDensity
    {Cell Face : Type*} [Fintype Cell] [Fintype Face]
    (topology : OwnerNeighbourTopology Cell Face)
    (traction : Face → Fin 3 → ℝ)
    (volume : Cell → ℝ) (cell : Cell) : Fin 3 → ℝ :=
  fun i => cellVectorFaceForce topology traction cell i / volume cell

/-- Volume-weighted work of the per-volume face-force divergence. -/
noncomputable def meshVolumeWeightedVectorWork
    {Cell Face : Type*} [Fintype Cell] [Fintype Face]
    (topology : OwnerNeighbourTopology Cell Face)
    (velocity : Cell → Fin 3 → ℝ)
    (traction : Face → Fin 3 → ℝ)
    (volume : Cell → ℝ) : ℝ :=
  ∑ cell : Cell,
    volume cell *
      dot3 (velocity cell)
        (cellVectorFaceForceDensity topology traction volume cell)

/-- Multiplying the per-volume force density by cell volume recovers the
integrated face-work sum exactly, provided every cell volume is positive.
This is the discrete power pairing used by the C++ transpose-stress path. -/
theorem mesh_volume_weighted_work_eq_integrated_face_work
    {Cell Face : Type*} [Fintype Cell] [Fintype Face]
    (topology : OwnerNeighbourTopology Cell Face)
    (velocity : Cell → Fin 3 → ℝ)
    (traction : Face → Fin 3 → ℝ)
    (volume : Cell → ℝ) (hvolume : ∀ cell, 0 < volume cell) :
    meshVolumeWeightedVectorWork topology velocity traction volume =
      meshCellVectorWork topology velocity traction := by
  classical
  unfold meshVolumeWeightedVectorWork cellVectorFaceForceDensity
  unfold meshCellVectorWork cellVectorFaceForce
  apply Finset.sum_congr rfl
  intro cell hcell
  simp [dot3]
  field_simp [ne_of_gt (hvolume cell)]

/-- Face work obtained by summing the cell work contributions associated
with that face's signed incidence. -/
noncomputable def incidenceVectorFaceWork
    {Cell Face : Type*} [Fintype Cell] [Fintype Face]
    (topology : OwnerNeighbourTopology Cell Face)
    (velocity : Cell → Fin 3 → ℝ)
    (traction : Face → Fin 3 → ℝ) (face : Face) : ℝ :=
  ∑ cell : Cell,
    dot3 (velocity cell)
      (fun i => ownerNeighbourIncidence topology cell face * traction face i)

/-- The mesh work equals the sum of the work of its individual shared faces.
This is the finite-sum interchange underlying the discrete integration by
parts identity; no face is duplicated by the algebraic definition. -/
theorem mesh_vector_work_eq_sum_incidence_face_work
    {Cell Face : Type*} [Fintype Cell] [Fintype Face]
    (topology : OwnerNeighbourTopology Cell Face)
    (velocity : Cell → Fin 3 → ℝ)
    (traction : Face → Fin 3 → ℝ) :
    meshCellVectorWork topology velocity traction =
      ∑ face : Face, incidenceVectorFaceWork topology velocity traction face := by
  classical
  unfold meshCellVectorWork cellVectorFaceForce incidenceVectorFaceWork
  have hdot (a b : Fin 3 → ℝ) :
      dot3 a b = ∑ i : Fin 3, a i * b i := by
    simp [dot3, Fin.sum_univ_succ]
    ring
  simp_rw [hdot, Finset.mul_sum]
  calc
    (∑ cell : Cell, ∑ i : Fin 3, ∑ face : Face,
        velocity cell i *
          (ownerNeighbourIncidence topology cell face * traction face i)) =
      ∑ cell : Cell, ∑ face : Face, ∑ i : Fin 3,
        velocity cell i *
          (ownerNeighbourIncidence topology cell face * traction face i) := by
        apply Finset.sum_congr rfl
        intro cell hc
        exact Finset.sum_comm
    _ = ∑ face : Face, ∑ cell : Cell, ∑ i : Fin 3,
        velocity cell i *
          (ownerNeighbourIncidence topology cell face * traction face i) := by
        exact Finset.sum_comm

/-- For an internal face, incidence work is exactly the owner-minus-neighbour
velocity jump dotted with the shared traction. -/
theorem internal_face_incidence_work_eq_velocity_jump
    {Cell Face : Type*} [Fintype Cell] [Fintype Face]
    (topology : OwnerNeighbourTopology Cell Face)
    (velocity : Cell → Fin 3 → ℝ)
    (traction : Face → Fin 3 → ℝ) (face : Face) (neighbour : Cell)
    (hneighbour : topology.neighbour face = some neighbour) :
    incidenceVectorFaceWork topology velocity traction face =
      dot3 (velocity (topology.owner face) - velocity neighbour) (traction face) := by
  classical
  have hdot (a b : Fin 3 → ℝ) :
      dot3 a b = ∑ i : Fin 3, a i * b i := by
    simp [dot3, Fin.sum_univ_succ]
    ring
  have hinc (i : Fin 3) :
      (∑ cell : Cell,
        velocity cell i * ownerNeighbourIncidence topology cell face) =
        velocity (topology.owner face) i - velocity neighbour i := by
    have howner :
        ∑ cell : Cell, velocity cell i *
          (if topology.owner face = cell then (1 : ℝ) else 0) =
          velocity (topology.owner face) i := by simp
    have hneigh :
        ∑ cell : Cell, velocity cell i *
          (if topology.neighbour face = some cell then (-1 : ℝ) else 0) =
          -velocity neighbour i := by
      rw [hneighbour]
      simp
    calc
      (∑ cell : Cell,
          velocity cell i * ownerNeighbourIncidence topology cell face) =
          (∑ cell : Cell, velocity cell i *
            (if topology.owner face = cell then (1 : ℝ) else 0)) +
          (∑ cell : Cell, velocity cell i *
            (if topology.neighbour face = some cell then (-1 : ℝ) else 0)) := by
        simp [ownerNeighbourIncidence, mul_add, Finset.sum_add_distrib]
      _ = velocity (topology.owner face) i - velocity neighbour i := by
        rw [howner, hneigh]
        ring
  calc
    incidenceVectorFaceWork topology velocity traction face =
        ∑ i : Fin 3,
          (∑ cell : Cell,
            velocity cell i * ownerNeighbourIncidence topology cell face) *
            traction face i := by
      unfold incidenceVectorFaceWork
      simp_rw [hdot, ← mul_assoc]
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl
      intro i hi
      rw [← Finset.sum_mul]
    _ = ∑ i : Fin 3,
          (velocity (topology.owner face) i - velocity neighbour i) *
            traction face i := by
      apply Finset.sum_congr rfl
      intro i hi
      rw [hinc i]
    _ = dot3 (velocity (topology.owner face) - velocity neighbour)
          (traction face) := by
      symm
      exact hdot _ _

/-- For a boundary face, incidence work is owner work only. -/
theorem boundary_face_incidence_work_eq_owner_work
    {Cell Face : Type*} [Fintype Cell] [Fintype Face]
    (topology : OwnerNeighbourTopology Cell Face)
    (velocity : Cell → Fin 3 → ℝ)
    (traction : Face → Fin 3 → ℝ) (face : Face)
    (hneighbour : topology.neighbour face = none) :
    incidenceVectorFaceWork topology velocity traction face =
      dot3 (velocity (topology.owner face)) (traction face) := by
  classical
  unfold incidenceVectorFaceWork ownerNeighbourIncidence
  simp [dot3, hneighbour, Finset.sum_add_distrib, Finset.sum_ite_eq']

/-- The canonical work contribution of a face, using the topology's
internal/boundary partition. The neighbour is selected only for internal
faces, whose existence is part of OwnerNeighbourTopology. -/
noncomputable def ownerNeighbourFaceWork
    {Cell Face : Type*} [Fintype Cell] [Fintype Face]
    (topology : OwnerNeighbourTopology Cell Face)
    (velocity : Cell → Fin 3 → ℝ)
    (traction : Face → Fin 3 → ℝ) (face : Face) : ℝ := by
  classical
  exact if h : face ∈ topology.internalFaces then
    let neighbour := Classical.choose (topology.internal_face_has_neighbour face h)
    dot3 (velocity (topology.owner face) - velocity neighbour) (traction face)
  else
    dot3 (velocity (topology.owner face)) (traction face)

/-- Every face's incidence work reduces to its physical owner/neighbour
velocity-jump or owner-only boundary work. -/
theorem incidence_face_work_eq_owner_neighbour_work
    {Cell Face : Type*} [Fintype Cell] [Fintype Face]
    (topology : OwnerNeighbourTopology Cell Face)
    (velocity : Cell → Fin 3 → ℝ)
    (traction : Face → Fin 3 → ℝ) (face : Face) :
    incidenceVectorFaceWork topology velocity traction face =
      ownerNeighbourFaceWork topology velocity traction face := by
  classical
  classical
  unfold ownerNeighbourFaceWork
  split_ifs with h
  · let neighbour := Classical.choose (topology.internal_face_has_neighbour face h)
    have hneighbour : topology.neighbour face = some neighbour :=
      Classical.choose_spec (topology.internal_face_has_neighbour face h)
    rw [internal_face_incidence_work_eq_velocity_jump
      topology velocity traction face neighbour hneighbour]
  · have hneighbour : topology.neighbour face = none :=
      topology.boundary_face_has_no_neighbour face h
    exact boundary_face_incidence_work_eq_owner_work
      topology velocity traction face hneighbour

/-- Mesh work is the sum of physical face work: internal faces contribute
the owner-minus-neighbour velocity jump, while boundary faces contribute
owner velocity dotted with the outward-oriented traction. -/
theorem mesh_vector_work_eq_owner_neighbour_face_work
    {Cell Face : Type*} [Fintype Cell] [Fintype Face]
    (topology : OwnerNeighbourTopology Cell Face)
    (velocity : Cell → Fin 3 → ℝ)
    (traction : Face → Fin 3 → ℝ) :
    meshCellVectorWork topology velocity traction =
      ∑ face : Face, ownerNeighbourFaceWork topology velocity traction face := by
  rw [mesh_vector_work_eq_sum_incidence_face_work]
  exact Finset.sum_congr rfl (fun face _ =>
    incidence_face_work_eq_owner_neighbour_work topology velocity traction face)

/-- Internal face work is the owner-minus-neighbour velocity jump dotted
with the one shared integrated traction. -/
def ownerNeighbourInternalVectorWork
    {Cell Face : Type*} [Fintype Cell] [Fintype Face]
    (topology : OwnerNeighbourTopology Cell Face)
    (velocity : Cell → Fin 3 → ℝ)
    (traction : Face → Fin 3 → ℝ) (face : Face)
    (neighbour : Cell) : ℝ :=
  dot3 (velocity (topology.owner face) - velocity neighbour) (traction face)

/-- Boundary face work is retained on its sole owner cell. -/
def ownerBoundaryVectorWork
    {Cell Face : Type*} [Fintype Cell] [Fintype Face]
    (topology : OwnerNeighbourTopology Cell Face)
    (velocity : Cell → Fin 3 → ℝ)
    (traction : Face → Fin 3 → ℝ) (face : Face) : ℝ :=
  dot3 (velocity (topology.owner face)) (traction face)

end CFDX.FiniteVolume
