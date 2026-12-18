// Serial benchmark using the same mesh and energy assembly as the MMS test.
#include "cfdx/core/solvers/scalar_diffusion.h"
#include "cfdx/core/linalg/hypre_amg.h"
#include "cfdx/core/linalg/gmres_solver.h"
#include "cfdx/core/linalg/linear_solver_context.h"
#include "cfdx/core/linalg/linear_solver_dispatch.h"
#include "cfdx/physics/energy_solver.h"
#include <chrono>
#include <iomanip>
#include <iostream>
#include <fstream>
#include <filesystem>
#include <unordered_map>
#include <string>
#include <vector>
#include <algorithm>
#include <cmath>
#include <limits>

using namespace cfdx::core;
using namespace cfdx::physics;

namespace {
using Clock = std::chrono::steady_clock;
double elapsed(Clock::time_point a) {
    return std::chrono::duration<double, std::milli>(Clock::now()-a).count();
}
double median(std::vector<double> x) {
    std::sort(x.begin(),x.end());
    const auto middle = x.size()/2;
    return x.size()%2 ? x[middle] : 0.5*(x[middle-1]+x[middle]);
}

struct TimedPC final : Preconditioner {
    NativeSmoothedAggregationAMGPreconditioner inner;
    mutable double apply_ms = 0;
    mutable int calls = 0;
    explicit TimedPC(bool null_space) : inner(null_space, false) {}
    bool setup(const SparseMatrix& A) override { return inner.setup(A); }
    bool apply(const Vector& r, Vector& z) const override {
        auto t=Clock::now();
        const bool ok=inner.apply(r,z);
        apply_ms+=elapsed(t);
        ++calls;
        return ok;
    }
    const char* name() const override { return "timed_sa"; }
};
Mesh make_cartesian_cube(std::size_t n)
{
    if (n == 0) throw std::invalid_argument("make_cartesian_cube: n must be positive");

    const double h = 1.0 / static_cast<double>(n);
    const std::size_t nc = n * n * n;
    Mesh m;
    m.points().resize(8 * nc);

    const auto cell_id = [n](std::size_t i, std::size_t j, std::size_t k) {
        return (k * n + j) * n + i;
    };

    for (std::size_t k = 0; k < n; ++k) {
        for (std::size_t j = 0; j < n; ++j) {
            for (std::size_t i = 0; i < n; ++i) {
                const std::size_t c = cell_id(i, j, k);
                const std::size_t b = 8 * c;
                const double x0 = static_cast<double>(i) * h, x1 = (static_cast<double>(i) + 1.0) * h;
                const double y0 = static_cast<double>(j) * h, y1 = (static_cast<double>(j) + 1.0) * h;
                const double z0 = static_cast<double>(k) * h, z1 = (static_cast<double>(k) + 1.0) * h;
                const double p[8][3] = {
                    {x0,y0,z0}, {x1,y0,z0}, {x1,y1,z0}, {x0,y1,z0},
                    {x0,y0,z1}, {x1,y0,z1}, {x1,y1,z1}, {x0,y1,z1}
                };
                for (std::size_t q = 0; q < 8; ++q)
                    m.points().set(b + q, p[q][0], p[q][1], p[q][2]);
            }
        }
    }

    std::vector<std::size_t> cell_faces(nc);
    std::vector<std::vector<std::size_t>> faces_per_cell(nc);

    struct FaceKey {
        std::size_t i, j, k, axis;
        bool operator==(const FaceKey& other) const {
            return i == other.i && j == other.j && k == other.k && axis == other.axis;
        }
    };
    struct FaceKeyHash {
        std::size_t operator()(const FaceKey& f) const {
            std::size_t h = f.i;
            h = h * 1315423911u + f.j;
            h = h * 1315423911u + f.k;
            h = h * 1315423911u + f.axis;
            return h;
        }
    };
    std::unordered_map<FaceKey, std::size_t, FaceKeyHash> face_map;

    auto add_or_get_face = [&](FaceKey key, std::initializer_list<std::size_t> vertices) {
        auto it = face_map.find(key);
        if (it != face_map.end()) return it->second;
        const std::size_t id = m.faces().n_faces();
        m.faces().push_face(std::vector<FaceIndex>(vertices.begin(), vertices.end()));
        face_map.emplace(key, id);
        return id;
    };

    const auto point = [](std::size_t c, std::size_t q) { return 8 * c + q; };

    for (std::size_t k = 0; k < n; ++k) {
        for (std::size_t j = 0; j < n; ++j) {
            for (std::size_t i = 0; i < n; ++i) {
                const std::size_t c = cell_id(i, j, k);
                auto face = [&](std::size_t axis, std::size_t fi, std::size_t fj, std::size_t fk,
                                std::initializer_list<std::size_t> v) {
                    return add_or_get_face({fi, fj, fk, axis}, v);
                };

                const std::size_t xm = face(0, i, j, k, {point(c,0),point(c,4),point(c,7),point(c,3)});
                const std::size_t xp = face(0, i + 1, j, k, {point(c,1),point(c,2),point(c,6),point(c,5)});
                const std::size_t ym = face(1, i, j, k, {point(c,0),point(c,1),point(c,5),point(c,4)});
                const std::size_t yp = face(1, i, j + 1, k, {point(c,3),point(c,7),point(c,6),point(c,2)});
                const std::size_t zm = face(2, i, j, k, {point(c,0),point(c,3),point(c,2),point(c,1)});
                const std::size_t zp = face(2, i, j, k + 1, {point(c,4),point(c,5),point(c,6),point(c,7)});
                faces_per_cell[c] = {xm, xp, ym, yp, zm, zp};
            }
        }
    }

    m.ownership().resize(m.n_faces());
    for (const auto& kv : face_map) {
        const FaceKey key = kv.first;
        const std::size_t f = kv.second;
        const bool lower_boundary = (key.axis == 0 ? key.i == 0 :
                                     key.axis == 1 ? key.j == 0 : key.k == 0);
        const bool upper_boundary = (key.axis == 0 ? key.i == n :
                                     key.axis == 1 ? key.j == n : key.k == n);
        const std::size_t owner_i = key.axis == 0
            ? (lower_boundary ? 0 : key.i - 1) : key.i;
        const std::size_t owner_j = key.axis == 1
            ? (lower_boundary ? 0 : key.j - 1) : key.j;
        const std::size_t owner_k = key.axis == 2
            ? (lower_boundary ? 0 : key.k - 1) : key.k;
        const std::size_t owner = cell_id(owner_i, owner_j, owner_k);
        m.ownership().set_owner(f, owner);
        if (lower_boundary || upper_boundary) {
            m.ownership().set_neighbour(f, FaceOwnership::BOUNDARY);
        } else {
            std::size_t ni = owner_i, nj = owner_j, nk = owner_k;
            if (key.axis == 0) ++ni;
            else if (key.axis == 1) ++nj;
            else ++nk;
            m.ownership().set_neighbour(f, static_cast<std::int64_t>(cell_id(ni, nj, nk)));
        }
    }

    for (std::size_t c = 0; c < nc; ++c)
        m.cells().push_cell(faces_per_cell[c]);

    return m;
}

// Exact same CSR, RHS and oracle for a separate PETSc process.
void export_case(const std::filesystem::path& dir, const std::string& kind,
                 const SparseMatrix& A, const Vector& b, const Vector& exact) {
    if (dir.empty()) return;
    std::filesystem::create_directories(dir);
    std::ofstream matrix(dir / (kind + ".mtx"));
    std::ofstream rhs(dir / (kind + ".rhs"));
    std::ofstream known(dir / (kind + ".exact"));
    matrix << "%%MatrixMarket matrix coordinate real general\n"
           << A.n_rows() << ' ' << A.n_cols() << ' ' << A.nnz() << '\n'
           << std::setprecision(17);
    rhs << std::setprecision(17);
    known << std::setprecision(17);
    for (std::size_t i = 0; i < A.n_rows(); ++i) {
        for (auto k = A.row_offsets_data()[i]; k < A.row_offsets_data()[i+1]; ++k)
            matrix << i+1 << ' ' << A.columns_data()[k]+1 << ' ' << A.values_data()[k] << '\n';
        rhs << b(i) << '\n';
        known << exact(i) << '\n';
    }
    if (!matrix || !rhs || !known) throw std::runtime_error("benchmark export failed");
}

bool benchmark(const std::string& kind, const SparseMatrix& A,
               const Vector& b, const Vector& known, bool nullspace,
               int reps, int mode) {
    bool passed = true;
    const auto n=A.n_rows();
    for (const int m : {0,1,2,3,4,5,6,7,8,9,10,11,12,13}) {
        if (mode >= 0 && mode != m) continue;
        SAOptions options{};
        double threshold=0.25;
        if(m>0) options.chebyshev_degree=m==5?2:(m==6?4:3);
        options.mis2_finest=(m==2 || m==4 || m>=7);
        if(m>=7 && m!=13) options.coarse_direct_limit=m==7?48:(m==8||m>=10?64:128);
        if(m==10 || m==11) options.chebyshev_degree=m==10?2:1;
        if(m==12) options.reuse_interpolation=true;
        if(m==13) options.mis2_second_level=true;
        options.normalized_strength=(m==3 || m==4);
        if(options.normalized_strength) threshold=0.08;
        std::vector<double> setup_ms,cold_ms,warm_ms,pc_ms,refresh_ms,refresh_solve_ms;
        std::size_t its=0, levels=0, first=0;
        double complexity=0, error=0, residual=0;
        bool ok=true;
        for(int repeat=0;repeat<reps;++repeat) {
            TimedPC pc(nullspace);
            pc.inner.configure_sa(options);
            pc.inner.configure_aggregation_strength_profile({threshold});
            auto t=Clock::now();
            if(!pc.setup(A)) {
                std::cerr << "setup failed: " << kind << " " << m << " " << pc.inner.last_error() << '\n';
                ok=false;break;
            }
            setup_ms.push_back(elapsed(t));
            auto sizes=pc.inner.hierarchy_level_sizes();
            levels=sizes.size(); first=sizes.size()>1?sizes[1]:0;
            complexity=pc.inner.operator_complexity();
            // The identical preconditioner and zero initial guess are used
            // twice. Cold solve constructs a fresh Krylov workspace; warm
            // solve reuses it and excludes setup and all oracle costs.
            LinearOperator op;
            op.size=n;
            op.apply=[&](const Vector& x,Vector& y){
                if(y.size()!=n)y.resize(n);
                A.matvec_into(x,y);
            };
            op.apply_fp64=op.apply;
            GmresWorkspace w;
            Vector x(n);
            for(int pass=0;pass<2;++pass) {
                x.fill(0.);
                pc.apply_ms=0;pc.calls=0;
                t=Clock::now();
                const auto report=solve_fgmres(op,b,x,35,250,1e-10,&pc,{},&w);
                const double ms=elapsed(t);
                if(pass==0) cold_ms.push_back(ms);
                else {warm_ms.push_back(ms);pc_ms.push_back(pc.apply_ms);}
                its=report.iterations;
                const auto current_residual = physical_relative_residual(A,x,b);
                residual = std::isfinite(current_residual)
                    ? std::max(residual,current_residual) : std::numeric_limits<double>::infinity();
                auto e=x-known;
                if(nullspace) {
                    double mean=0;
                    for(std::size_t i=0;i<n;++i) mean+=e(i);
                    mean/=n;
                    for(std::size_t i=0;i<n;++i) e(i)-=mean;
                }
                const auto current_error = e.norm2()/known.norm2();
                error = std::isfinite(current_error)
                    ? std::max(error,current_error) : std::numeric_limits<double>::infinity();
                if(report.status!=SolverStatus::CONVERGED || !(residual<=1e-9) || !(error<=1e-7)) {
                    ok=false;
                    break;
                }
            }
            if(ok && options.reuse_interpolation) {
                auto scaled = A;
                for (std::size_t k = 0; k < scaled.nnz(); ++k) scaled.values_data()[k] *= 2.0;
                const auto scaled_rhs = b * 2.0;
                t = Clock::now();
                ok = pc.inner.update_values(scaled);
                refresh_ms.push_back(elapsed(t));
                if (ok) {
                    x.fill(0.0);
                    op.apply = [&](const Vector& in, Vector& out) {
                        if (out.size() != n) out.resize(n);
                        scaled.matvec_into(in, out);
                    };
                    op.apply_fp64 = op.apply;
                    t = Clock::now();
                    const auto report = solve_fgmres(op,scaled_rhs,x,35,250,1e-10,&pc,{},&w);
                    refresh_solve_ms.push_back(elapsed(t));
                    const auto current_residual = physical_relative_residual(scaled,x,scaled_rhs);
                    residual = std::isfinite(current_residual)
                        ? std::max(residual,current_residual) : std::numeric_limits<double>::infinity();
                    auto e = x-known;
                    if (nullspace) {
                        double mean = 0.0;
                        for (std::size_t i=0;i<n;++i) mean+=e(i);
                        mean/=n;
                        for (std::size_t i=0;i<n;++i) e(i)-=mean;
                    }
                    const auto current_error = e.norm2()/known.norm2();
                    error = std::isfinite(current_error)
                        ? std::max(error,current_error) : std::numeric_limits<double>::infinity();
                    ok = report.status==SolverStatus::CONVERGED && residual<=1e-9 && error<=1e-7;
                }
            }
            if(!ok)break;
        }
        passed=passed&&ok;
        const auto md=[](const auto& v){return v.empty()?0.:median(v);};
        std::cout << kind << ',' << n << ',' << m << ',' << ok << ',' << levels
                  << ',' << first << ',' << complexity << ',' << its << ','
                  << md(setup_ms) << ',' << md(cold_ms) << ',' << md(warm_ms)
                  << ',' << md(pc_ms) << ',' << residual << ',' << error
                  << ',' << md(refresh_ms) << ',' << md(refresh_solve_ms) << std::endl;
    }
    return passed;
}
} // namespace
int main(int argc,char** argv) {
    const std::size_t n=argc>1?std::stoul(argv[1]):24;
    const int reps=argc>2?std::stoi(argv[2]):5;
    const int mode=argc>3?std::stoi(argv[3]):-1;
    if(n<4||n>64||reps<1||mode< -1||mode>13)return 2;
    const std::filesystem::path export_dir = argc>4?argv[4]:"";
    bool ok=true;
    std::cout << std::setprecision(10)
              << "kind,n,mode,pass,levels,first,complexity,iters,setup_ms,cold_solve_ms,warm_solve_ms,pc_apply_ms,residual,error,refresh_ms,refresh_solve_ms\n";
    {
        const auto mesh=make_cartesian_cube(n);
        const auto g=make_geometry_cache(mesh);
        auto boundary=PoissonBoundaryCondition::neumann(mesh.n_faces());
        for(std::size_t f=0;f<mesh.n_faces();++f)
            if(mesh.ownership().neighbour(f)<0)boundary.face_values[f]=0.;
        std::vector<double> source(mesh.n_cells(),0.);
        Vector rhs;
        const auto A=assemble_cell_diffusion_matrix(mesh,boundary,1.0,source,rhs,g);
        Vector known(mesh.n_cells());
        for(std::size_t i=0;i<known.size();++i)
            known(i)=std::cos(std::acos(-1.)*g.cell_centres[i].x)+0.4*std::cos(std::acos(-1.)*g.cell_centres[i].y);
        A.matvec_into(known,rhs);
        export_case(export_dir,"pressure",A,rhs,known);
        ok=benchmark("pressure",A,rhs,known,true,reps,mode)&&ok;
    }
    {
        auto mesh = make_cartesian_cube(n);
        for (std::size_t point = 0; point < mesh.points().size(); ++point) {
            const double x = mesh.points().x(point);
            const double y = mesh.points().y(point);
            const double z = mesh.points().z(point);
            mesh.points().set(point, x + 0.65 * y, y + 0.25 * z, z);
        }
        const auto geo = build_fv_geometry(mesh);
        const auto nc = mesh.n_cells();
        Field<double, Location::FACE> phi(mesh.n_faces(), "mass_flux", "kg/s", 1);
        Field<double, Location::CELL> temperature(nc, "temperature", "K", 1);
        Field<double, Location::CELL> source(nc, "source", "W/m3", 1);
        phi.fill(0.0);
        temperature.fill(350.0);
        source.fill(0.0);
        ScalarBoundaryFaceConditions bc(mesh.n_faces());
        for (std::size_t f = 0; f < mesh.n_faces(); ++f) {
            if (mesh.ownership().neighbour(f) >= 0) continue;
            const auto& c = geo.face_centres[f];
            const double x = c.x - 0.65 * (c.y - 0.25 * c.z);
            if (std::abs(x) > 1e-12 && std::abs(x - 1.0) > 1e-12) continue;
            bc.specified[f] = 1;
            bc.conditions[f].type = ScalarBoundaryFaceCondition::Type::FIXED_VALUE;
            bc.conditions[f].value = x < 0.5 ? 400.0 : 300.0;
        }
        Vector known(nc, 0.0);
        const double pi = std::acos(-1.0);
        for (std::size_t i = 0; i < nc; ++i) {
            const auto& c = geo.cell_centres[i];
            const double y = c.y - 0.25 * c.z;
            const double x = c.x - 0.65 * y;
            known(i) = std::cos(pi * x) + 0.4 * std::cos(pi * y) + 0.1 * std::cos(pi * c.z);
        }
        for (const bool flip : {false, true}) {
            std::vector<double> conductivity(nc, 1.0);
            for (std::size_t i = 0; i < nc; ++i)
                if ((i % n < n / 2) == flip) conductivity[i] = 16.0;
            const auto eq = assemble_energy_equation(mesh, geo, phi, source, temperature,
                EnergySolverControls{}, {}, nullptr, nullptr, &conductivity, &bc, &temperature);
            // Manufactured linear RHS on the assembled matrix. This verifies
            // algebraic convergence, not the physical heat-field discretization.
            Vector rhs(nc, 0.0);
            eq.matrix.matvec_into(known, rhs);
            export_case(export_dir,flip?"conduction_B":"conduction_A",eq.matrix,rhs,known);
            ok=benchmark(flip?"conduction_B":"conduction_A",eq.matrix,rhs,known,false,reps,mode)&&ok;
        }
    }
    return ok?0:1;
}
