// Research-only FP64 bridge for the real production SST scalar kernels.
// No solver thresholds or production dispatch are modified.
#include "cfdx/physics/sst_strain_rate.h"
#include "cfdx/physics/turbulence_models.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>

namespace {
using Gradient = std::array<double, 9>;
using Wide = long double;
constexpr double eps = std::numeric_limits<double>::epsilon();
constexpr double tiny = std::numeric_limits<double>::denorm_min();
constexpr double largest = std::numeric_limits<double>::max();

static_assert(std::numeric_limits<double>::is_iec559, "IEEE FP64 required");
static_assert(std::numeric_limits<double>::digits == 53, "binary64 required");
static_assert(std::numeric_limits<Wide>::digits > 53 &&
              std::numeric_limits<Wide>::max_exponent > 4300 &&
              std::numeric_limits<Wide>::min_exponent < -4300,
              "research oracle requires extended precision and exponent range");

struct Inputs {
    double k, omega, strain, a1, f2;
};

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

// Independent full 3x3 contraction, with conversion BEFORE addition.
Wide strain_reference(const Gradient& g) {
    Wide sum = 0;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            const Wide s = (static_cast<Wide>(g[3*i+j]) + g[3*j+i]) / 2;
            sum += s*s;
        }
    }
    return std::sqrt(2*sum);
}

// Express the maximum-denominator ratio as a minimum of two ratios.
Wide viscosity_reference(const Inputs& p) {
    const Wide omega_branch = static_cast<Wide>(p.k) / p.omega;
    if (p.strain == 0 || p.f2 == 0) return omega_branch;
    const Wide strain_branch = (static_cast<Wide>(p.a1)*p.k) /
                                (static_cast<Wide>(p.strain)*p.f2);
    return std::min(omega_branch, strain_branch);
}

// Candidate for comparison ONLY: raw paired sums avoid losing tiny shear
// when taking the symmetric mean, and scaling precedes every square.
double strain_scaled(const Gradient& g) {
    for (double v : g)
        if (!std::isfinite(v)) throw std::invalid_argument("nonfinite gradient");
    const std::array<double, 6> s{g[0],g[4],g[8],
                                  g[1]+g[3],g[2]+g[6],g[5]+g[7]};
    double scale = 0;
    for (double v : s) {
        if (!std::isfinite(v)) throw std::overflow_error("paired shear overflow");
        scale = std::max(scale, std::abs(v));
    }
    if (scale == 0) return 0;
    double sum = 0;
    for (std::size_t i = 0; i < s.size(); ++i) {
        const double r = s[i]/scale;
        sum += (i < 3 ? 2.0 : 1.0)*r*r;
    }
    const double result = scale*std::sqrt(sum);
    if (!std::isfinite(result)) throw std::overflow_error("strain overflow");
    return result;
}

struct ScaledProduct { double m; int e; };

ScaledProduct product(double a, double b) {
    if (a == 0 || b == 0) return {0,0};
    int ea = 0, eb = 0, ec = 0;
    const double ma = std::frexp(a, &ea);
    const double mb = std::frexp(b, &eb);
    const double m = std::frexp(ma*mb, &ec);
    return {m,ea+eb+ec};
}

ScaledProduct larger(ScaledProduct a, ScaledProduct b) {
    if (a.m == 0) return b;
    if (b.m == 0) return a;
    if (a.e != b.e) return a.e > b.e ? a : b;
    return a.m >= b.m ? a : b;
}

// Candidate for valid scalar SST inputs, never called by production.
double viscosity_scaled(const Inputs& p) {
    if (!std::isfinite(p.k) || !std::isfinite(p.omega) ||
        !std::isfinite(p.strain) || !std::isfinite(p.a1) ||
        !std::isfinite(p.f2) || p.k < 0 || p.omega <= 0 ||
        p.strain < 0 || p.a1 <= 0 || p.f2 < 0 || p.f2 > 1)
        throw std::invalid_argument("invalid SST input");
    if (p.k == 0) return 0;
    const auto n = product(p.a1,p.k);
    const auto d = larger(product(p.a1,p.omega),product(p.strain,p.f2));
    const double result = std::ldexp(n.m/d.m,n.e-d.e);
    if (!std::isfinite(result)) throw std::overflow_error("viscosity overflow");
    return result;
}

double viscosity_production(const Inputs& p) {
    return cfdx::physics::sst_eddy_viscosity(p.k,p.omega,p.strain,p.a1,p.f2);
}

bool close(double actual, Wide ref) {
    if (!std::isfinite(actual) || actual < 0) return false;
    if (ref == 0) return actual == 0;
    // Do not classify rounded-to-zero as accurate if reference rounds nonzero.
    if (actual == 0) return static_cast<double>(ref) == 0;
    const Wide error = std::abs(static_cast<Wide>(actual)-ref);
    return error <= 16*static_cast<Wide>(eps)*std::abs(ref) +
                    2*static_cast<Wide>(tiny);
}

struct Counts { unsigned finite = 0, overflow = 0; Wide worst = 0; };

template<class Evaluate>
void check_candidate(Evaluate evaluate, Wide ref, Counts& counts) {
    // Values beyond DBL_MAX are outside the finite mathematical range.
    // Permit rounding to DBL_MAX only in its immediate boundary neighborhood.
    const bool overflow = ref > static_cast<Wide>(largest);
    double actual = 0;
    bool threw = false;
    try { actual = evaluate(); }
    catch (const std::overflow_error&) { threw = true; }
    if (overflow) {
        require(threw || (std::isfinite(actual) && actual == largest &&
                          ref <= static_cast<Wide>(largest)*(1+static_cast<Wide>(eps))),
                "candidate did not report overflow");
        ++counts.overflow;
        return;
    }
    require(!threw && close(actual,ref),"candidate differs from wide oracle");
    if (ref >= std::numeric_limits<double>::min())
        counts.worst = std::max(counts.worst,std::abs(static_cast<Wide>(actual)-ref)/ref);
    ++counts.finite;
}

template<class Evaluate>
unsigned diagnose(const char* label, Evaluate evaluate, Wide ref) {
    try {
        const double value = evaluate();
        if (close(value,ref)) {
            std::cout << "diagnostic " << label << ": conforms\n";
            return 0;
        }
        std::cout << "diagnostic " << label << ": mismatch " << value
                  << " reference " << ref << '\n';
    } catch (const std::exception& e) {
        std::cout << "diagnostic " << label << ": exception " << e.what()
                  << " reference " << ref << '\n';
    }
    return 1; // recorded counterexample, not a production acceptance gate
}

template<class Evaluate>
void require_invalid(Evaluate evaluate) {
    try { (void)evaluate(); }
    catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("invalid input accepted");
}

void invalid_domain() {
    Gradient g{};
    for (double bad : {std::numeric_limits<double>::quiet_NaN(),
                       std::numeric_limits<double>::infinity()}) {
        g[4] = bad;
        require_invalid([&]{return strain_scaled(g);});
        require_invalid([&]{return cfdx::physics::sst_strain_rate_magnitude(g);});
    }
    const std::array<Inputs, 6> bad{{
        {-1,1,1,0.31,1}, {1,0,1,0.31,1}, {1,1,-1,0.31,1},
        {1,1,1,0,1}, {1,1,1,0.31,2}, {1,1,1,0.31,-1}
    }};
    for (const auto& p : bad) {
        require_invalid([&]{return viscosity_scaled(p);});
        require_invalid([&]{return viscosity_production(p);});
    }
    std::cout << "PASS 8 invalid input contracts (production and candidate)\n";
}

void normal_domain() {
    const std::array<Gradient, 5> cases{{
        {}, {0,3,0,0,0,0,0,0}, {0,3,0,-3,0,0,0,0},
        {2,1,-2,3,-1,4,0,1,-1}, {2,1,3,4,2,6,7,8,2}
    }};
    for (const auto& g : cases) {
        const Wide ref = strain_reference(g);
        require(close(cfdx::physics::sst_strain_rate_magnitude(g),ref),
                "production strain mismatch on normal domain");
    }
    require(cfdx::physics::sst_strain_rate_magnitude(cases[1]) == 3,
            "simple shear normalization");
    require(cfdx::physics::sst_strain_rate_magnitude(cases[2]) == 0,
            "rigid rotation must cancel");
    // Include both max branches, their exact transition and one ULP on each side.
    for (double f2 : {0.0,0.25,0.5,1.0}) {
        for (int j = -40; j <= 40; ++j) {
            const double omega = std::ldexp(1.0,j);
            const double a1 = 0.5;
            const double edge = f2 == 0 ? omega : a1*omega/f2;
            for (double strain : {0.0,std::nextafter(edge,0.0),edge,
                                  std::nextafter(edge,largest),2*edge}) {
                const Inputs p{1.25,omega,strain,a1,f2};
                const Wide ref = viscosity_reference(p);
                require(close(viscosity_production(p),ref),"normal SST branch mismatch");
                require(close(viscosity_scaled(p),ref),"candidate SST branch mismatch");
            }
        }
    }
    std::cout << "PASS normal domain: 5 gradients, 1620 SST inputs\n";
}

void extreme_domain() {
    Counts strain,viscosity;
    unsigned mismatches = 0;
    const std::array<Gradient, 6> edge{{
        {1e-200,0,0,0,0,0,0,0}, {1e200,0,0,0,0,0,0,0},
        {0,tiny,0,0,0,0,0,0}, {0,tiny,tiny,0,0,0,0,0,0},
        {0,largest,0,-largest,0,0,0,0,0},
        {0,largest,0,largest,0,0,0,0,0}
    }};
    for (std::size_t i = 0; i < edge.size(); ++i) {
        const auto& g = edge[i];
        const Wide ref = strain_reference(g);
        check_candidate([&]{return strain_scaled(g);},ref,strain);
        if (ref <= largest)
            mismatches += diagnose("strain extreme",[&]{return cfdx::physics::sst_strain_rate_magnitude(g);},ref);
    }
    require(strain_scaled(edge[2]) == tiny,"single subnormal shear lost");
    require(strain_scaled(edge[3]) == tiny,"two subnormal shears rounded incorrectly");
    require(strain_scaled(edge[4]) == 0,"opposite extreme shear failed to cancel");
    const std::array<Inputs, 5> v{{
        {1,1e308,0,2,0}, {1e308,1e308,0,2,0},
        {1e-200,1e-200,0,1e-200,0}, {0,1e-200,0,1e-200,0},
        {tiny,1,0,1,0}
    }};
    for (const auto& p : v) {
        const Wide ref = viscosity_reference(p);
        check_candidate([&]{return viscosity_scaled(p);},ref,viscosity);
        mismatches += diagnose("viscosity extreme",[&]{return viscosity_production(p);},ref);
    }
    require(viscosity_scaled(v[4]) == tiny,"subnormal viscosity lost");

    std::mt19937_64 rng(1262);
    auto sample = [&]() {
        const int e = static_cast<int>(rng()%1801)-900;
        const double m = 0.5 + static_cast<double>(rng()%1024)/2048;
        return std::ldexp(m,e);
    };
    for (unsigned i = 0; i < 10000; ++i) {
        Gradient g{};
        for (auto& x : g) x = (rng()%2 ? 1.0 : -1.0)*sample();
        check_candidate([&]{return strain_scaled(g);},strain_reference(g),strain);
        const Inputs p{sample(),sample(),sample(),sample(),
                       std::ldexp(1.0,-static_cast<int>(rng()%1001))};
        check_candidate([&]{return viscosity_scaled(p);},viscosity_reference(p),viscosity);
    }
    std::cout << "PASS scaled strain: " << strain.finite << " finite, "
              << strain.overflow << " overflow; worst normal relative error "
              << strain.worst << '\n';
    std::cout << "PASS scaled viscosity: " << viscosity.finite << " finite, "
              << viscosity.overflow << " overflow; worst normal relative error "
              << viscosity.worst << '\n';
    std::cout << "Production extreme discrepancies (diagnostic only): "
              << mismatches << '\n';
}
} // namespace

int main() {
    try {
        require(std::numeric_limits<double>::has_denorm == std::denorm_present,
                "subnormal support required");
        invalid_domain();
        normal_domain();
        extreme_domain();
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "FAIL SST FP64: " << e.what() << '\n';
        return 1;
    }
}
