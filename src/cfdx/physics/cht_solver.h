#pragma once

#include "cfdx/core/field/field.h"
#include "cfdx/physics/energy_solver.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace cfdx::physics {

struct ChtInterfaceControls {
    std::string region1_patch;
    std::string region2_patch;
    double conductivity1 = 1.0;
    double conductivity2 = 1.0;
    double tolerance = 1e-8;
    std::size_t max_iterations = 100;
    double relaxation = 0.8;
    double matching_tolerance = 1e-8;
    double temperature_tolerance = 1e-8;
    double area_relative_tolerance = 1e-6;
    double vertex_matching_tolerance = 1e-8;
    // Bound |1+n1.n2| for unit outward normals at a conformal interface.
    double normal_opposition_tolerance = 1e-8;
};

struct ChtInterfaceFacePair {
    std::size_t face1 = 0;
    std::size_t face2 = 0;
    std::size_t cell1 = 0;
    std::size_t cell2 = 0;
};

inline std::vector<ChtInterfaceFacePair> match_cht_interface(
    const cfdx::core::Mesh& mesh1, const FvGeometry& g1,
    const cfdx::core::Mesh& mesh2, const FvGeometry& g2,
    const ChtInterfaceControls& c)
{
    if(c.region1_patch.empty() || c.region2_patch.empty() ||
       !std::isfinite(c.conductivity1) || !std::isfinite(c.conductivity2) ||
       !std::isfinite(c.tolerance) || !std::isfinite(c.relaxation) ||
       !std::isfinite(c.matching_tolerance) ||
       !std::isfinite(c.temperature_tolerance) ||
       !std::isfinite(c.area_relative_tolerance) ||
       !std::isfinite(c.vertex_matching_tolerance) ||
       !std::isfinite(c.normal_opposition_tolerance) ||
       c.conductivity1<=0.0 || c.conductivity2<=0.0 ||
       c.tolerance<=0.0 || c.max_iterations==0 ||
       !(c.relaxation>0.0 && c.relaxation<=1.0) ||
       c.matching_tolerance<=0.0 || c.temperature_tolerance<=0.0 ||
       c.area_relative_tolerance<=0.0 ||
       c.vertex_matching_tolerance<=0.0 ||
       !(c.normal_opposition_tolerance>0.0 && c.normal_opposition_tolerance<1.0))
        throw std::invalid_argument("invalid CHT interface controls");

    const auto validate_geometry = [](const cfdx::core::Mesh& mesh,
                                      const FvGeometry& g) {
        if (g.face_centres.size()!=mesh.n_faces() ||
            g.face_area_vectors.size()!=mesh.n_faces() ||
            g.face_patch.size()!=mesh.n_faces() ||
            g.cell_centres.size()!=mesh.n_cells() ||
            g.cell_volumes.size()!=mesh.n_cells())
            throw std::invalid_argument("CHT geometry does not match the region mesh");
    };
    validate_geometry(mesh1,g1);
    validate_geometry(mesh2,g2);

    std::size_t p1=mesh1.boundary().n_patches();
    std::size_t p2=mesh2.boundary().n_patches();
    for(std::size_t p=0;p<p1;++p)
        if(mesh1.boundary().patch(p).name==c.region1_patch) { p1=p; break; }
    for(std::size_t p=0;p<p2;++p)
        if(mesh2.boundary().patch(p).name==c.region2_patch) { p2=p; break; }
    if(p1>=mesh1.boundary().n_patches() || p2>=mesh2.boundary().n_patches())
        throw std::invalid_argument("CHT interface patch not found");

    const auto& f1=mesh1.boundary().patch(p1).face_ids;
    const auto& f2=mesh2.boundary().patch(p2).face_ids;
    if(f1.empty() || f2.empty())
        throw std::invalid_argument("CHT interface patches must be non-empty");
    if(f1.size()!=f2.size())
        throw std::invalid_argument("CHT interface face count mismatch");

    const auto validate_faces = [](const cfdx::core::Mesh& mesh,
                                   const FvGeometry& g, std::size_t patch) {
        if (mesh.boundary().patch(patch).type==cfdx::core::PatchType::EMPTY)
            throw std::invalid_argument("CHT interface cannot be an EMPTY patch");
        std::vector<bool> seen(mesh.n_faces(),false);
        for (const auto f : mesh.boundary().patch(patch).face_ids) {
            if (f>=mesh.n_faces() || mesh.ownership().neighbour(f)>=0 ||
                mesh.ownership().owner(f)>=mesh.n_cells() ||
                g.face_patch[f]!=patch)
                throw std::invalid_argument("CHT interface requires valid boundary faces");
            if (seen[f])
                throw std::invalid_argument("CHT interface has duplicate boundary faces");
            seen[f]=true;
            const auto& sf=g.face_area_vectors[f];
            const auto& cf=g.face_centres[f];
            const auto& cc=g.cell_centres[mesh.ownership().owner(f)];
            const double area=sf.mag();
            if (!(area>0.0) || !std::isfinite(area) ||
                !std::isfinite(cf.x) || !std::isfinite(cf.y) || !std::isfinite(cf.z) ||
                !std::isfinite(cc.x) || !std::isfinite(cc.y) || !std::isfinite(cc.z) ||
                !(sf.dot(cf-cc)>0.0))
                throw std::invalid_argument("CHT interface geometry must be finite and outward-oriented");
            const double distance=boundary_normal_distance(g,f,mesh.ownership().owner(f));
            if (!(distance>0.0) || !std::isfinite(distance))
                throw std::invalid_argument("CHT interface normal distance must be finite and positive");
        }
    };
    validate_faces(mesh1,g1,p1);
    validate_faces(mesh2,g2,p2);
    const auto is_impermeable_interface = [](cfdx::core::PatchType type) {
        return type == cfdx::core::PatchType::WALL ||
               type == cfdx::core::PatchType::INTERFACE;
    };
    if (!is_impermeable_interface(mesh1.boundary().patch(p1).type) ||
        !is_impermeable_interface(mesh2.boundary().patch(p2).type))
        throw std::invalid_argument(
            "CHT interface patches must be impermeable wall/interface patches");

    std::vector<bool> used(f2.size(),false);
    std::vector<ChtInterfaceFacePair> pairs;
    pairs.reserve(f1.size());

    std::vector<bool> used1(mesh1.n_faces(), false);
    const auto valid_geometry_face = [](const cfdx::core::Mesh& mesh,
                                        const FvGeometry& geometry,
                                        std::size_t face) {
        return face < mesh.n_faces() &&
               face < geometry.face_centres.size() &&
               face < geometry.face_area_vectors.size();
    };

    for(const auto face1:f1) {
        if (!valid_geometry_face(mesh1, g1, face1) || used1[face1])
            throw std::invalid_argument("CHT interface contains an invalid or duplicate face");
        const auto owner1 = mesh1.ownership().owner(face1);
        if (owner1 >= mesh1.n_cells())
            throw std::runtime_error("CHT interface face has an invalid owner cell");

        double best=std::numeric_limits<double>::infinity();
        std::size_t bestj=f2.size();
        for(std::size_t j=0;j<f2.size();++j) {
            if (used[j]) continue;
            if (!valid_geometry_face(mesh2, g2, f2[j]))
                throw std::invalid_argument("CHT interface contains an invalid face on region 2");
            const auto owner2 = mesh2.ownership().owner(f2[j]);
            if (owner2 >= mesh2.n_cells())
                throw std::runtime_error("CHT interface face has an invalid owner cell");
            const double d=(g1.face_centres[face1]-g2.face_centres[f2[j]]).mag();
            if (!std::isfinite(d))
                throw std::runtime_error("CHT interface face-centre distance is non-finite");
            if(d<best) { best=d; bestj=j; }
        }
        if(bestj==f2.size() || best>c.matching_tolerance)
            throw std::runtime_error("CHT interface face matching failed");

        const auto face2 = f2[bestj];
        const auto nverts1 = mesh1.faces().face_size(face1);
        const auto nverts2 = mesh2.faces().face_size(face2);
        if (nverts1 == 0 || nverts1 != nverts2)
            throw std::runtime_error("CHT interface face vertex-count mismatch");

        const auto* offsets1 = mesh1.faces().offsets_data();
        const auto* offsets2 = mesh2.faces().offsets_data();
        const auto* ids1 = mesh1.faces().vertices_data();
        const auto* ids2 = mesh2.faces().vertices_data();
        std::vector<bool> vertex_used(nverts2, false);
        for (std::size_t i = 0; i < nverts1; ++i) {
            const auto v1 = ids1[offsets1[face1] + i];
            if (v1 >= mesh1.points().size())
                throw std::runtime_error("CHT interface face has an invalid vertex index");
            bool found_vertex = false;
            for (std::size_t j = 0; j < nverts2; ++j) {
                if (vertex_used[j]) continue;
                const auto v2 = ids2[offsets2[face2] + j];
                if (v2 >= mesh2.points().size())
                    throw std::runtime_error("CHT interface face has an invalid vertex index");
                const double dx = mesh1.points().x(v1) - mesh2.points().x(v2);
                const double dy = mesh1.points().y(v1) - mesh2.points().y(v2);
                const double dz = mesh1.points().z(v1) - mesh2.points().z(v2);
                const double distance = std::hypot(std::hypot(dx, dy), dz);
                if (std::isfinite(distance) && distance <= c.vertex_matching_tolerance) {
                    vertex_used[j] = true;
                    found_vertex = true;
                    break;
                }
            }
            if (!found_vertex)
                throw std::runtime_error("CHT interface vertex conformity failed");
        }

        const auto& normal1 = g1.face_area_vectors[face1];
        const auto& normal2 = g2.face_area_vectors[face2];
        const double a1 = normal1.mag();
        const double a2 = normal2.mag();
        if (!(a1 > 0.0) || !(a2 > 0.0) ||
            !std::isfinite(a1) || !std::isfinite(a2))
            throw std::runtime_error("CHT interface face area is invalid");
        const double area_scale=std::max({a1,a2,1e-30});
        if(std::abs(a1-a2)/area_scale>c.area_relative_tolerance)
            throw std::runtime_error("CHT interface face area mismatch");

        const double normal_cosine = normal1.dot(normal2) / (a1 * a2);
        if (!std::isfinite(normal_cosine) ||
            normal_cosine > -1.0 + c.normal_opposition_tolerance)
            throw std::invalid_argument("CHT interface requires opposite outward normals");

        used[bestj]=true;
        used1[face1]=true;
        pairs.push_back({
            face1,face2,owner1,mesh2.ownership().owner(face2)
        });
    }
    return pairs;
}

struct ChtSolveResult {
    bool converged=false;
    std::size_t iterations=0;
    double interface_imbalance=0.0;
    double interface_temperature_change=0.0;
};

// Method contract: docs/audits/10-thermique-cht.md
inline ChtSolveResult solve_two_region_cht(
    const cfdx::core::Mesh& mesh1, const FvGeometry& g1,
    const cfdx::core::Mesh& mesh2, const FvGeometry& g2,
    const cfdx::core::Field<double,cfdx::core::Location::FACE>& flux1,
    const cfdx::core::Field<double,cfdx::core::Location::FACE>& flux2,
    cfdx::core::Field<double,cfdx::core::Location::CELL>& T1,
    cfdx::core::Field<double,cfdx::core::Location::CELL>& T2,
    const cfdx::core::Field<double,cfdx::core::Location::CELL>& source1,
    const cfdx::core::Field<double,cfdx::core::Location::CELL>& source2,
    const EnergySolverControls& energy1,
    const EnergySolverControls& energy2,
    const ChtInterfaceControls& controls,
    const ScalarBoundaryConditions& bcs1 = {},
    const ScalarBoundaryConditions& bcs2 = {})
{
    // Validate both regions before either solve can modify a temperature.
    // Preserve the early checks from PR #1095 when consolidating with #1097.
    validate_energy_controls(energy1);
    validate_energy_controls(energy2);
    if (energy1.dt!=energy2.dt)
        throw std::invalid_argument("CHT regions must use the same physical time step");
    const auto validate_region = [](const cfdx::core::Mesh& mesh,
                                    const FvGeometry& geometry,
                                    const auto& flux, const auto& temperature,
                                    const auto& source) {
        if (flux.size()!=mesh.n_faces() || flux.dimension()!=1 ||
            temperature.size()!=mesh.n_cells() || temperature.dimension()!=1 ||
            source.size()!=mesh.n_cells() || source.dimension()!=1 ||
            geometry.cell_volumes.size()!=mesh.n_cells())
            throw std::invalid_argument("CHT region field dimensions do not match the mesh");
        for (std::size_t i=0;i<mesh.n_cells();++i) {
            if (!std::isfinite(source(i)))
                throw std::invalid_argument("CHT region source must be finite");
            if (!std::isfinite(temperature(i)))
                throw std::invalid_argument("CHT region temperature must be finite");
            if (!(geometry.cell_volumes[i]>0.0) || !std::isfinite(geometry.cell_volumes[i]))
                throw std::invalid_argument("CHT region volumes must be finite and positive");
        }
        for (std::size_t f=0;f<mesh.n_faces();++f)
            if (!std::isfinite(flux(f)))
                throw std::invalid_argument("CHT region mass flux must be finite");
    };
    validate_region(mesh1,g1,flux1,T1,source1);
    validate_region(mesh2,g2,flux2,T2,source2);
    // The interface update and its flux audit must use the same conductivities
    // as the two regional energy operators. Otherwise the interface can report
    // zero imbalance while the assembled energy equations carry different heat
    // rates. Reject contradictory contracts before mutating either temperature.
    const auto conductivity_matches = [](double interface_k, double energy_k) {
        if (!std::isfinite(interface_k) || !std::isfinite(energy_k) ||
            !(interface_k > 0.0) || !(energy_k > 0.0))
            return false;
        const double scale = std::max(std::abs(interface_k), std::abs(energy_k));
        return std::abs(interface_k - energy_k) <= 1e-12 * scale;
    };
    if (!conductivity_matches(controls.conductivity1, energy1.conductivity) ||
        !conductivity_matches(controls.conductivity2, energy2.conductivity))
        throw std::invalid_argument(
            "CHT interface conductivities must match the regional energy conductivities");

    const auto pairs=match_cht_interface(mesh1,g1,mesh2,g2,controls);
    // This kernel couples conductive heat through an impermeable interface.
    // Advected enthalpy crossing a fluid/solid interface is not represented
    // by its two-resistance law and must not be silently omitted from it.
    for (const auto& p : pairs)
        if (flux1(p.face1)!=0.0 || flux2(p.face2)!=0.0)
            throw std::invalid_argument("CHT conductive interface must be impermeable (zero mass flux)");
    // Geometry matching allows small differences between the two areas.
    // Balance integrated powers, not flux densities, using the conductances
    // of the regional Dirichlet operators (the regional k is authoritative).
    std::vector<std::pair<double,double>> conductance;
    conductance.reserve(pairs.size());
    for (const auto& p : pairs) {
        const double h1=energy1.conductivity*g1.face_area_vectors[p.face1].mag()
            /boundary_normal_distance(g1,p.face1,p.cell1);
        const double h2=energy2.conductivity*g2.face_area_vectors[p.face2].mag()
            /boundary_normal_distance(g2,p.face2,p.cell2);
        if (!(h1>0.0) || !(h2>0.0) || !std::isfinite(h1+h2))
            throw std::invalid_argument("CHT interface conductances must be finite and positive");
        conductance.emplace_back(h1,h2);
    }
    ChtSolveResult result;
    const auto T1_previous_time=T1;
    const auto T2_previous_time=T2;
    std::vector<double> previous_interface_temperature(pairs.size(), std::numeric_limits<double>::quiet_NaN());

    std::vector<double> interface_step(pairs.size(), 0.0);
    for(std::size_t iter=1;iter<=controls.max_iterations;++iter) {
        ScalarBoundaryFaceValues fv1,fv2;

        // Method contract: docs/audits/10-thermique-cht.md. Use the same
        // boundary-normal distance convention as the energy operator.
        // A shared interface temperature balances the two regional
        // conductive powers at the fixed point.
        for(std::size_t i=0;i<pairs.size();++i) {
            const auto& p=pairs[i];
            const auto [h1,h2]=conductance[i];
            const double Tint=iter==1 ? (h1*T1(p.cell1)+h2*T2(p.cell2))/(h1+h2)
                : previous_interface_temperature[i]+interface_step[i];
            auto& values1=fv1.values[controls.region1_patch];
            auto& values2=fv2.values[controls.region2_patch];
            if(values1.size()!=mesh1.n_faces()) values1.resize(mesh1.n_faces(),0.0);
            if(values2.size()!=mesh2.n_faces()) values2.resize(mesh2.n_faces(),0.0);
            values1[p.face1]=Tint;
            values2[p.face2]=Tint;
        }

        auto r1=solve_energy(mesh1,g1,flux1,T1,source1,energy1,bcs1,&fv1,nullptr,&T1_previous_time);
        auto r2=solve_energy(mesh2,g2,flux2,T2,source2,energy2,bcs2,&fv2,nullptr,&T2_previous_time);
        if(!r1.converged || !r2.converged)
            throw std::runtime_error("CHT region energy solve did not converge");

        const auto q1_face=reconstruct_energy_face_flux(mesh1,g1,flux1,T1,energy1,bcs1,&fv1);
        const auto q2_face=reconstruct_energy_face_flux(mesh2,g2,flux2,T2,energy2,bcs2,&fv2);
        double qimb=0.0, qscale=1e-30, dtint=0.0;
        for(std::size_t i=0;i<pairs.size();++i) {
            const auto& p=pairs[i];
            const auto [h1,h2]=conductance[i];
            const double Tint=fv1.values.at(controls.region1_patch)[p.face1];
            const double q1=q1_face(p.face1);
            const double q2=q2_face(p.face2);
            if (!std::isfinite(q1) || !std::isfinite(q2))
                throw std::runtime_error("CHT interface power is non-finite");
            const double gap=q1+q2;
            if (!std::isfinite(gap))
                throw std::runtime_error("CHT interface power mismatch is non-finite");
            qimb=std::max(qimb,std::abs(gap));
            interface_step[i]=controls.relaxation*(gap/(h1+h2));
            qscale=std::max(qscale,std::abs(q1));
            qscale=std::max(qscale,std::abs(q2));
            const double current_tint=Tint;
            if(std::isfinite(previous_interface_temperature[i]))
                dtint=std::max(dtint,std::abs(current_tint-previous_interface_temperature[i]));
            previous_interface_temperature[i]=current_tint;
        }
        result.interface_imbalance=qimb/qscale;
        result.interface_temperature_change=dtint;
        result.iterations=iter;

        if(iter > 1 &&
           result.interface_imbalance<=controls.tolerance &&
           result.interface_temperature_change<=controls.temperature_tolerance) {
            result.converged=true;
            break;
        }
    }
    return result;
}

} // namespace cfdx::physics
