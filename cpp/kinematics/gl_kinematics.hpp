#pragma once

#include <array>
#include <complex>
#include <cstddef>
#include <functional>
#include <vector>

namespace green_laplace {

using Complex = std::complex<double>;
using Spectrum = std::vector<Complex>;

// Row-major y by x. The inverse transform includes normalization by nx*ny.
using Transform = std::function<Spectrum(const Spectrum&, bool inverse)>;

struct Grid {
    std::size_t nx, ny;
    double lx, ly, depth;
};

struct Mode {
    double kx, ky;
    Complex amplitude; // one-sided physical elevation at t=0
};

struct FlatPotential {
    Spectrum phi;
    Spectrum phi_t;
};

struct Plan {
    Grid grid;
    std::vector<FlatPotential> terms;
};

struct Fields {
    double phi = 0, u = 0, v = 0, w = 0, p = 0; // p = -phi_t
};

struct Sample {
    Fields total;
    std::array<Fields, 3> terms{};
};

struct Point { double x, y, z; };

struct Options {
    int rank = 8;
    double grid_tolerance = 1e-10;
    bool allow_shallow_second_order = false;
    double peak_depth = 0; // zero selects the strongest input mode
};

Plan make_plan(const Grid& grid, const std::vector<Mode>& modes, double gravity,
               double time, int order, const Transform& fft, const Options& options = {});
std::vector<Sample> horizontal_plane(const Plan& plan, double z, const Transform& fft);
std::vector<Sample> evaluate_points(const Plan& plan, const std::vector<Point>& points);

} // namespace green_laplace
