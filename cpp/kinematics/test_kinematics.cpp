#include "fftw_transform.hpp"
#include "gl_kinematics.hpp"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

using namespace green_laplace;

namespace {

constexpr double pi = 3.14159265358979323846;
constexpr double g = 9.81;
constexpr Complex I{0, 1};

void compare(const Fields& a, const Fields& b, double tolerance) {
    for (const auto& values : {std::pair{a.phi, b.phi}, {a.u, b.u}, {a.v, b.v},
                               {a.w, b.w}, {a.p, b.p}}) {
        if (!std::isfinite(values.first) || std::abs(values.first - values.second) > tolerance) {
            throw std::runtime_error("field disagreement: " + std::to_string(values.first)
                                     + " vs " + std::to_string(values.second));
        }
    }
}

void stokes() {
    const Grid grid{24, 20, 2 * pi, 2 * pi, 1.5};
    FftwTransform backend(grid.nx, grid.ny);
    const Transform fft = std::ref(backend);
    const Complex amplitude{0.06, 0.02};
    const double t = 0.27, k = std::sqrt(2.0), kh = k * grid.depth;
    const double omega = std::sqrt(g * k * std::tanh(kh));
    const double sh = std::sinh(kh);
    const std::array<Complex, 3> phi0{
        -I * g * amplitude / omega,
        -3.0 * I * omega * amplitude * amplitude * std::cosh(2 * kh) / (8 * std::pow(sh, 4)),
        I * omega * k * amplitude * amplitude * amplitude * (-11 + 2 * std::cosh(2 * kh))
            * std::cosh(3 * kh) / (64 * std::pow(sh, 7))};
    const auto plan = make_plan(grid, {{1, 1, amplitude}}, g, t, 3, fft);
    const std::vector<Point> points{{0.37, 0.11, -0.2}, {1.2, 0.37, -0.9},
                                    {0.55, 0.18, -grid.depth}, {0.37, 0.55, 0}};
    const auto samples = evaluate_points(plan, points);
    for (std::size_t i = 0; i < points.size(); ++i) {
        const auto& point = points[i];
        for (std::size_t j = 0; j < phi0.size(); ++j) {
            const double n = static_cast<double>(j + 1);
            const auto phi = phi0[j] * std::exp(I * n * (point.x + point.y - omega * t))
                             * std::cosh(n * k * (point.z + grid.depth)) / std::cosh(n * kh);
            compare(samples[i].terms[j], {phi.real(), (I * n * phi).real(), (I * n * phi).real(),
                n * k * std::tanh(n * k * (point.z + grid.depth)) * phi.real(),
                (I * n * omega * phi).real()}, 5e-12);
        }
    }
    const auto bottom = horizontal_plane(plan, -grid.depth, fft);
    for (const auto& value : bottom) {
        if (value.total.w != 0) throw std::runtime_error("nonzero vertical velocity at bottom");
    }
    const auto plane = horizontal_plane(plan, -0.3, fft);
    const std::size_t ix = 3, iy = 5;
    const Point point{ix * grid.lx / grid.nx, iy * grid.ly / grid.ny, -0.3};
    compare(plane[iy * grid.nx + ix].total, evaluate_points(plan, {point})[0].total, 3e-14);
}

void three_waves(const char* csv) {
    const Grid grid{32, 32, 2 * pi / 0.4, 2 * pi / 0.4, 1.8};
    FftwTransform backend(grid.nx, grid.ny);
    const Transform fft = std::ref(backend);
    const std::vector<Mode> modes{{0.4, 0, {0.12, 0.03}}, {0.8, 0.4, {0.09, -0.04}},
                                  {1.2, -0.8, {0.08, 0.02}}};
    const double time = 0.43, z = -0.37;
    const auto plan = make_plan(grid, modes, g, time, 3, fft);
    const auto plane = horizontal_plane(plan, z, fft);
    Spectrum phi(plane.size()), pressure(plane.size());
    for (std::size_t i = 0; i < plane.size(); ++i) {
        phi[i] = plane[i].terms[2].phi;
        pressure[i] = plane[i].terms[2].p;
    }
    double omega = 0;
    for (const auto& mode : modes) {
        const double k = std::hypot(mode.kx, mode.ky);
        omega += std::sqrt(g * k * std::tanh(k * grid.depth));
    }
    const auto factor = 2.0 * std::exp(I * omega * time) / static_cast<double>(plane.size());
    const std::size_t bin = (grid.ny - 1) * grid.nx + 6;
    const double q = std::hypot(2.4, -0.4);
    const Complex exact = Complex(-0.00016582623137774725, 0.00230774838667365)
                          * std::cosh(q * (grid.depth + z)) / std::cosh(q * grid.depth);
    const double phi_error = std::abs(fft(phi, false)[bin] * factor / exact - 1.0);
    const double p_error = std::abs(fft(pressure, false)[bin] * factor / (I * omega * exact) - 1.0);
    if (phi_error >= 5e-5 || p_error >= 5e-5) throw std::runtime_error("distinct triad failed");
    std::cout << "Three-wave relative errors: phi33=" << phi_error << ", p33=" << p_error << '\n';
    if (csv) {
        std::ofstream out(csv);
        if (!out) throw std::runtime_error("could not open output CSV");
        out << std::setprecision(17);
        for (const auto& sample : plane) {
            const auto& f = sample.total;
            out << f.phi << ',' << f.u << ',' << f.v << ',' << f.w << ',' << f.p << '\n';
        }
    }
}

} // namespace

int main(int argc, char** argv) try {
    stokes();
    three_waves(argc > 1 ? argv[1] : nullptr);
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
