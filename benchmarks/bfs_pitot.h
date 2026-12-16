#pragma once
#include <cstddef>
#include <cmath>
#include <stdexcept>

namespace bfs {
// Driver & Seegmiller (1985), Driver, Seegmiller & Marvin (1987).
// AGARD CMP32 cmp32d01.dat, Table 4a, alpha=0, x/H=-4, Z=0.
// Use each wall's U/Ue shape with Ue/Uref=1 (LDV station 1).
// Exclude zero padding and the duplicate 29.85 mm row. Add no-slip at d=0.
struct Sample { double d, u; };
inline constexpr Sample step_side[] = {
    {0.00,0.000}, {0.18,0.442}, {0.23,0.469}, {0.35,0.532},
    {0.55,0.575}, {0.85,0.617}, {1.35,0.663}, {1.85,0.697},
    {2.35,0.721}, {3.10,0.749}, {3.85,0.774}, {4.85,0.802},
    {6.35,0.838}, {7.85,0.867}, {9.85,0.905}, {11.85,0.932},
    {13.85,0.959}, {15.85,0.981}, {16.85,0.990}, {17.85,0.994},
    {19.85,0.998}, {21.85,0.998}, {24.85,0.998}, {29.85,0.999},
    {47.85,1.000},
};
inline constexpr Sample opposite[] = {
    {0.00,0.000}, {0.15,0.397}, {0.26,0.492}, {0.36,0.532},
    {0.56,0.566}, {0.81,0.594}, {1.31,0.639}, {2.06,0.687},
    {3.06,0.731}, {4.06,0.769}, {5.06,0.804}, {6.56,0.848},
    {8.06,0.886}, {10.06,0.932}, {12.06,0.968}, {14.06,0.990},
    {16.06,0.999}, {18.06,1.000}, {20.06,1.000}, {25.06,1.000},
    {35.06,1.000}, {45.06,1.000}, {47.81,1.000},
};

template<std::size_t N>
inline double interpolate_pitot(const Sample (&data)[N], double d) {
    for (std::size_t i=1; i<N; ++i) {
        const auto a=data[i-1], b=data[i];
        if (d<=b.d) return a.u+(b.u-a.u)*((d-a.d)/(b.d-a.d));
    }
    return data[N-1].u;
}
inline double pitot_velocity(double y_over_h) {
    if (!(y_over_h>=1 && y_over_h<=9))
        throw std::invalid_argument("Outside CMP32 inlet");
    return y_over_h<=5 ? interpolate_pitot(step_side,(y_over_h-1)*12.7)
                       : interpolate_pitot(opposite,(9-y_over_h)*12.7);
}
} // namespace bfs
