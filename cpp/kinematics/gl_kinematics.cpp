#include "gl_kinematics.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace green_laplace {
namespace {

constexpr double pi = 3.14159265358979323846;
constexpr Complex I{0, 1};
using Mask = std::vector<unsigned char>;
using TimeSpectra = std::array<Spectrum, 4>;

struct Jet {
    Complex value{}, dt{}, dtt{};
};

Jet operator+(const Jet& a, const Jet& b) {
    return {a.value + b.value, a.dt + b.dt, a.dtt + b.dtt};
}

Jet operator-(const Jet& a, const Jet& b) {
    return {a.value - b.value, a.dt - b.dt, a.dtt - b.dtt};
}

Jet operator*(const Jet& a, const Jet& b) {
    return {a.value * b.value, a.dt * b.value + a.value * b.dt,
            a.dtt * b.value + 2.0 * a.dt * b.dt + a.value * b.dtt};
}

Jet operator*(double scale, const Jet& a) {
    return {scale * a.value, scale * a.dt, scale * a.dtt};
}

using Field = std::vector<Jet>;

struct State {
    Field eta, ex, ey, px, py, pz, pzz, ptz, pxz, pyz, pzzz, ptzz;
};

struct PairSpectra {
    TimeSpectra eta, phi;
};

struct RuleNode { double node, weight; };

std::vector<RuleNode> laguerre_rule(int rank) {
    std::vector<RuleNode> rule;
    double x = 0;
    for (int j = 0; j < rank; ++j) {
        if (j == 0) x = 3.0 / (1.0 + 2.4 * rank);
        else if (j == 1) x += 15.0 / (1.0 + 2.5 * rank);
        else {
            const double k = j - 1;
            x += (1.0 + 2.55 * k) / (1.9 * k) * (x - rule[j - 2].node);
        }

        double previous = 0;
        for (int step = 0; step < 30; ++step) {
            double p = 1;
            previous = 0;
            for (int l = 1; l <= rank; ++l) {
                const double older = previous;
                previous = p;
                p = ((2.0 * l - 1 - x) * previous - (l - 1) * older) / l;
            }
            const double correction = p * x / (rank * (p - previous));
            if (std::abs(correction) <= 8 * std::numeric_limits<double>::epsilon() * x) {
                rule.push_back({x, x / (rank * rank * previous * previous)});
                break;
            }
            x -= correction;
        }
        if (rule.size() != static_cast<std::size_t>(j + 1)) {
            throw std::runtime_error("Gauss-Laguerre root did not converge");
        }
    }
    return rule;
}

double mode_index(std::size_t i, std::size_t n) {
    return i < n / 2 ? static_cast<double>(i)
                     : static_cast<double>(i) - static_cast<double>(n);
}

struct Wavenumbers {
    std::vector<double> x, y, k;

    explicit Wavenumbers(const Grid& grid)
        : x(grid.nx * grid.ny), y(x.size()), k(x.size()) {
        for (std::size_t iy = 0; iy < grid.ny; ++iy) {
            for (std::size_t ix = 0; ix < grid.nx; ++ix) {
                const auto j = iy * grid.nx + ix;
                x[j] = 2 * pi / grid.lx * mode_index(ix, grid.nx);
                y[j] = 2 * pi / grid.ly * mode_index(iy, grid.ny);
                k[j] = std::hypot(x[j], y[j]);
            }
        }
    }
};

struct Geometry {
    Wavenumbers q;
    std::vector<double> nu;
    const Transform& fft;

    Geometry(const Grid& grid, const Transform& transform)
        : q(grid), nu(q.k.size()), fft(transform) {
        for (std::size_t i = 0; i < nu.size(); ++i) {
            q.x[i] *= grid.depth;
            q.y[i] *= grid.depth;
            q.k[i] *= grid.depth;
            nu[i] = std::sqrt(q.k[i] * std::tanh(q.k[i]));
        }
    }

    Spectrum transform(const Spectrum& field, bool inverse) const {
        Spectrum result = fft(field, inverse);
        if (result.size() != nu.size()) throw std::invalid_argument("FFT returned the wrong size");
        return result;
    }
};

Mask sum_support(const Geometry& geometry, const Mask& a, const Mask& b) {
    const auto size = a.size();
    Spectrum first(size), second(size);
    for (std::size_t i = 0; i < size; ++i) {
        first[i] = a[i];
        second[i] = b[i];
    }
    first = geometry.transform(first, false);
    second = geometry.transform(second, false);
    for (std::size_t i = 0; i < size; ++i) first[i] *= second[i];
    first = geometry.transform(first, true);
    Mask result(size);
    for (std::size_t i = 0; i < size; ++i) result[i] = first[i].real() > 0.5;
    return result;
}

void restrict_spectrum(Spectrum& spectrum, const Mask& mask) {
    double peak = 0;
    for (std::size_t i = 0; i < spectrum.size(); ++i) {
        if (mask[i]) peak = std::max(peak, std::abs(spectrum[i]));
    }
    const double cutoff = peak * 16 * std::numeric_limits<double>::epsilon()
                          * std::max(1.0, std::log2(spectrum.size()));
    for (std::size_t i = 0; i < spectrum.size(); ++i) {
        if (!mask[i] || std::abs(spectrum[i]) < cutoff) spectrum[i] = 0;
    }
}

double peak_frequency(double q) { return std::sqrt(q * std::tanh(q)); }

struct BranchNode { double tau, scale, sign; };

std::vector<BranchNode> branch_nodes(const std::vector<RuleNode>& rule, double peak, int order) {
    std::vector<BranchNode> nodes;
    for (double sign : {1.0, -1.0}) {
        const double scale = order * peak_frequency(peak) - sign * peak_frequency(order * peak);
        if (!std::isfinite(scale) || scale <= 0) throw std::invalid_argument("invalid GL scale");
        for (const auto& node : rule) {
            nodes.push_back({node.node / scale, 0.5 * node.weight * std::exp(node.node) / scale, sign});
        }
    }
    return nodes;
}

Spectrum damp(const Geometry& geometry, const Spectrum& eta, const Mask& mask,
              double tau, double shift) {
    Spectrum result(eta.size());
    for (std::size_t i = 0; i < eta.size(); ++i) {
        if (mask[i]) result[i] = eta[i] * std::exp(-(geometry.nu[i] - shift) * tau);
    }
    return result;
}

PairSpectra linear_spectra(const Geometry& geometry, const Spectrum& input) {
    PairSpectra result;
    result.eta[0] = input;
    result.phi[0].resize(input.size());
    for (std::size_t i = 0; i < input.size(); ++i) {
        if (geometry.nu[i] > 0) result.phi[0][i] = -I * input[i] / geometry.nu[i];
    }
    for (int degree = 1; degree <= 3; ++degree) {
        result.eta[degree].resize(input.size());
        result.phi[degree].resize(input.size());
        for (std::size_t i = 0; i < input.size(); ++i) {
            result.eta[degree][i] = -I * geometry.nu[i] * result.eta[degree - 1][i];
            result.phi[degree][i] = -I * geometry.nu[i] * result.phi[degree - 1][i];
        }
    }
    return result;
}

template<class Multiplier>
Field physical_field(const Geometry& geometry, const TimeSpectra& spectra, Multiplier multiplier,
                     int derivatives, int start = 0) {
    Field result(geometry.nu.size());
    for (int d = 0; d <= derivatives; ++d) {
        Spectrum work = spectra[start + d];
        for (std::size_t i = 0; i < work.size(); ++i) work[i] *= multiplier(i);
        work = geometry.transform(work, true);
        for (std::size_t i = 0; i < work.size(); ++i) {
            if (d == 0) result[i].value = work[i];
            else if (d == 1) result[i].dt = work[i];
            else result[i].dtt = work[i];
        }
    }
    return result;
}

State physical_state(const Geometry& geometry, const PairSpectra& spectra,
                     int derivatives, bool cubic_self = false) {
    const auto identity = [](std::size_t) { return 1.0; };
    const auto dx = [&](std::size_t i) { return I * geometry.q.x[i]; };
    const auto dy = [&](std::size_t i) { return I * geometry.q.y[i]; };
    const auto gz = [&](std::size_t i) { return geometry.nu[i] * geometry.nu[i]; };
    const auto gz2 = [&](std::size_t i) { return geometry.q.k[i] * geometry.q.k[i]; };
    State state;
    state.eta = physical_field(geometry, spectra.eta, identity, derivatives);
    state.ex = physical_field(geometry, spectra.eta, dx, derivatives);
    state.ey = physical_field(geometry, spectra.eta, dy, derivatives);
    state.px = physical_field(geometry, spectra.phi, dx, derivatives);
    state.py = physical_field(geometry, spectra.phi, dy, derivatives);
    state.pz = physical_field(geometry, spectra.phi, gz, derivatives);
    state.pzz = physical_field(geometry, spectra.phi, gz2, derivatives);
    state.ptz = physical_field(geometry, spectra.phi, gz, derivatives, 1);
    if (cubic_self) {
        state.pxz = physical_field(geometry, spectra.phi, [&](auto i) { return dx(i) * gz(i); }, derivatives);
        state.pyz = physical_field(geometry, spectra.phi, [&](auto i) { return dy(i) * gz(i); }, derivatives);
        state.pzzz = physical_field(geometry, spectra.phi, [&](auto i) { return gz(i) * gz2(i); }, derivatives);
        state.ptzz = physical_field(geometry, spectra.phi, gz2, derivatives, 1);
    }
    return state;
}

struct Sources { Field k, d; };

Sources quadratic_sources(const State& a, const State& b) {
    Sources s{Field(a.eta.size()), Field(a.eta.size())};
    for (std::size_t i = 0; i < s.k.size(); ++i) {
        s.k[i] = 0.5 * (a.px[i] * b.ex[i] + a.py[i] * b.ey[i] - a.eta[i] * b.pzz[i]);
        s.d[i] = 0.5 * (a.eta[i] * b.ptz[i] + 0.5 * (
            a.px[i] * b.px[i] + a.py[i] * b.py[i] + a.pz[i] * b.pz[i]));
    }
    return s;
}

Sources cubic_sources(const State& f, const State& p) {
    Sources s{Field(f.eta.size()), Field(f.eta.size())};
    for (std::size_t i = 0; i < s.k.size(); ++i) {
        const auto& eta = f.eta[i];
        const Jet pair_k = f.px[i] * p.ex[i] + f.py[i] * p.ey[i] + p.px[i] * f.ex[i]
                           + p.py[i] * f.ey[i] - eta * p.pzz[i] - p.eta[i] * f.pzz[i];
        const Jet pair_d = eta * p.ptz[i] + p.eta[i] * f.ptz[i] + f.px[i] * p.px[i]
                           + f.py[i] * p.py[i] + f.pz[i] * p.pz[i];
        const Jet direct_k = eta * (f.pxz[i] * f.ex[i] + f.pyz[i] * f.ey[i])
                             - 0.5 * (eta * eta * f.pzzz[i]);
        const Jet direct_d = 0.5 * (eta * eta * f.ptzz[i]) + eta * (
            f.px[i] * f.pxz[i] + f.py[i] * f.pyz[i] + f.pz[i] * f.pzz[i]);
        s.k[i] = 0.5 * pair_k + 0.25 * direct_k;
        s.d[i] = 0.5 * pair_d + 0.25 * direct_d;
    }
    return s;
}

void accumulate(const Geometry& geometry, const Sources& sources, const Mask& mask,
                const BranchNode& node, double shift, PairSpectra& result, int derivatives,
                bool elevation) {
    Spectrum k(mask.size()), d(mask.size());
    for (int derivative = 0; derivative <= derivatives; ++derivative) {
        const auto member = derivative == 0 ? &Jet::value
                            : derivative == 1 ? &Jet::dt : &Jet::dtt;
        for (std::size_t i = 0; i < mask.size(); ++i) {
            k[i] = sources.k[i].*member;
            d[i] = sources.d[i].*member;
        }
        auto k_hat = geometry.transform(k, false);
        auto d_hat = geometry.transform(d, false);
        restrict_spectrum(k_hat, mask);
        restrict_spectrum(d_hat, mask);
        for (std::size_t i = 0; i < mask.size(); ++i) {
            if (!mask[i]) continue;
            const double nu = geometry.nu[i];
            const double factor = node.scale * std::exp((node.sign * nu - shift) * node.tau);
            result.phi[derivative][i] += factor * (-I * d_hat[i] - node.sign * k_hat[i] / nu);
            if (elevation && derivative < 2) {
                result.eta[derivative][i] += factor * (node.sign * nu * d_hat[i] - I * k_hat[i]);
            }
        }
    }
}

PairSpectra zero_spectra(std::size_t size, int derivatives, bool elevation) {
    PairSpectra result;
    for (int d = 0; d <= derivatives; ++d) {
        result.phi[d].resize(size);
        if (elevation && d < 2) result.eta[d].resize(size);
    }
    return result;
}

struct Channel { Mask support; double shift; };

std::vector<Channel> radial_channels(const Geometry& geometry, const Mask& support,
                                    double minimum, double maximum) {
    std::vector<Channel> channels;
    const double midpoint = (minimum + maximum) / 2;
    for (int bin : {0, 1}) {
        Mask mask(support.size());
        double lo = std::numeric_limits<double>::infinity(), hi = -lo;
        for (std::size_t i = 0; i < support.size(); ++i) {
            if (!support[i] || (geometry.nu[i] < midpoint) != (bin == 0)) continue;
            mask[i] = 1;
            lo = std::min(lo, geometry.nu[i]);
            hi = std::max(hi, geometry.nu[i]);
        }
        if (lo <= hi) {
            channels.push_back({std::move(mask), (lo + hi) / 2});
        }
    }
    return channels;
}

PairSpectra solve_pairs(const Geometry& geometry, const Spectrum& eta,
                        const std::vector<Channel>& channels,
                        const std::vector<std::vector<Mask>>& masks,
                        const std::vector<BranchNode>& nodes, int derivatives,
                        bool elevation) {
    auto solution = zero_spectra(eta.size(), derivatives, elevation);
    for (const auto& node : nodes) {
        std::vector<State> state;
        for (const auto& channel : channels) {
            const auto damped = damp(geometry, eta, channel.support, node.tau, channel.shift);
            state.push_back(physical_state(geometry, linear_spectra(geometry, damped), derivatives));
        }
        for (std::size_t a = 0; a < channels.size(); ++a) {
            for (std::size_t b = 0; b < channels.size(); ++b) {
                const auto source = quadratic_sources(state[a], state[b]);
                accumulate(geometry, source, masks[a][b], node,
                           channels[a].shift + channels[b].shift, solution, derivatives, elevation);
            }
        }
    }
    return solution;
}

double max_frequency(const Geometry& geometry, const Mask& mask) {
    double maximum = 0;
    for (std::size_t i = 0; i < mask.size(); ++i) {
        if (mask[i]) maximum = std::max(maximum, geometry.nu[i]);
    }
    return maximum;
}

void validate_grid(const Grid& grid) {
    if (grid.nx < 2 || grid.ny < 2 || grid.nx % 2 || grid.ny % 2 ||
        grid.nx > std::numeric_limits<std::size_t>::max() / grid.ny ||
        !(std::isfinite(grid.lx) && grid.lx > 0 && std::isfinite(grid.ly) && grid.ly > 0 &&
          std::isfinite(grid.depth) && grid.depth > 0)) {
        throw std::invalid_argument("positive domain lengths, depth and even grid sizes are required");
    }
}

void validate_plan(const Plan& plan) {
    validate_grid(plan.grid);
    const auto size = plan.grid.nx * plan.grid.ny;
    if (plan.terms.empty() || plan.terms.size() > 3) {
        throw std::invalid_argument("plan must contain between one and three harmonic orders");
    }
    for (const auto& term : plan.terms) {
        if (term.phi.size() != size || term.phi_t.size() != size) {
            throw std::invalid_argument("potential spectra do not match the plan grid");
        }
    }
}

void validate_point(const Grid& grid, const Point& point) {
    if (!std::isfinite(point.x) || !std::isfinite(point.y) || !std::isfinite(point.z) ||
        point.z < -grid.depth || point.z > 0) {
        throw std::invalid_argument("points require finite coordinates and -depth <= z <= 0");
    }
}

std::pair<double, double> vertical_transfer(double k, double z, double depth) {
    const double decay = std::exp(k * z) / (1 + std::exp(-2 * k * depth));
    const double reflected = -2 * k * (z + depth);
    return {decay * (1 + std::exp(reflected)), -k * decay * std::expm1(reflected)};
}

void add(Fields& out, const Fields& part) {
    out.phi += part.phi;
    out.u += part.u;
    out.v += part.v;
    out.w += part.w;
    out.p += part.p;
}

FlatPotential dimensional(PairSpectra spectra, double depth, double gravity) {
    const double phi_scale = depth * std::sqrt(gravity * depth);
    const double time_scale = std::sqrt(gravity / depth);
    for (auto& phi : spectra.phi[0]) phi *= phi_scale;
    for (auto& phi_t : spectra.phi[1]) phi_t *= phi_scale * time_scale;
    for (const auto* values : {&spectra.phi[0], &spectra.phi[1]}) {
        for (auto v : *values) {
            if (!std::isfinite(v.real()) || !std::isfinite(v.imag())) {
                throw std::runtime_error("GL kinematics produced non-finite potential coefficients");
            }
        }
    }
    return {std::move(spectra.phi[0]), std::move(spectra.phi[1])};
}

} // namespace

Plan make_plan(const Grid& grid, const std::vector<Mode>& modes, double gravity,
               double time, int order, const Transform& fft, const Options& options) {
    validate_grid(grid);
    if (!std::isfinite(gravity) || gravity <= 0 || !std::isfinite(time) ||
        order < 1 || order > 3 || options.rank < 4 || options.rank > 16 || !fft ||
        !std::isfinite(options.grid_tolerance) || options.grid_tolerance < 0 ||
        !std::isfinite(options.peak_depth) || options.peak_depth < 0) {
        throw std::invalid_argument("invalid reconstruction order, rank, gravity, time or FFT");
    }
    const Geometry geometry(grid, fft);
    const auto size = grid.nx * grid.ny;
    Spectrum eta(size);
    const double time_scale = std::sqrt(gravity / grid.depth);
    const double dkx = 2 * pi / grid.lx, dky = 2 * pi / grid.ly;
    for (const auto& mode : modes) {
        if (!std::isfinite(mode.kx) || !std::isfinite(mode.ky) ||
            !std::isfinite(mode.amplitude.real()) || !std::isfinite(mode.amplitude.imag()) ||
            mode.kx <= 0) throw std::invalid_argument("finite strict-forward modes are required");
        const double x = std::round(mode.kx / dkx), y = std::round(mode.ky / dky);
        const double tolerance = options.grid_tolerance * std::max(1.0, std::hypot(mode.kx, mode.ky));
        if (std::abs(mode.kx - x * dkx) > tolerance || std::abs(mode.ky - y * dky) > tolerance) {
            throw std::invalid_argument("each mode must lie on the requested FFT grid");
        }
        if (x < 1 || x >= static_cast<double>(grid.nx / 2) ||
            std::abs(y) >= static_cast<double>(grid.ny / 2)) {
            throw std::invalid_argument("a parent mode reaches the FFT Nyquist boundary");
        }
        const auto iy = static_cast<std::size_t>(y < 0 ? y + static_cast<double>(grid.ny) : y);
        const auto i = iy * grid.nx + static_cast<std::size_t>(x);
        eta[i] += (static_cast<double>(size) / grid.depth) * mode.amplitude;
    }
    const auto peak_it = std::max_element(eta.begin(), eta.end(), [](Complex a, Complex b) {
        return std::abs(a) < std::abs(b);
    });
    const double peak_amplitude = std::abs(*peak_it);
    if (peak_amplitude == 0) throw std::invalid_argument("nonzero input is required");
    const auto peak_index = static_cast<std::size_t>(peak_it - eta.begin());
    for (std::size_t i = 0; i < size; ++i) {
        if (eta[i] != Complex{}) eta[i] *= std::exp(-I * geometry.nu[i] * time_scale * time);
    }
    Plan plan{grid, {dimensional(linear_spectra(geometry, eta), grid.depth, gravity)}};
    if (order == 1) return plan;

    Mask support(size);
    double minimum = std::numeric_limits<double>::infinity(), maximum = 0;
    const double cutoff = 1e-13 * std::max(1.0, peak_amplitude);
    for (std::size_t i = 0; i < size; ++i) {
        if (std::abs(eta[i]) <= cutoff) {
            eta[i] = 0;
            continue;
        }
        const double q = geometry.q.k[i];
        if ((order == 3 && q <= 0.5) || (order == 2 && q < 0.3 && !options.allow_shallow_second_order)) {
            throw std::invalid_argument("parent kh is outside the selected GL order's domain");
        }
        if (order * std::abs(mode_index(i % grid.nx, grid.nx)) >= static_cast<double>(grid.nx / 2)
            || order * std::abs(mode_index(i / grid.nx, grid.ny)) >= static_cast<double>(grid.ny / 2)) {
            throw std::invalid_argument("positive-sum support reaches the FFT Nyquist boundary");
        }
        support[i] = 1;
        minimum = std::min(minimum, geometry.nu[i]);
        maximum = std::max(maximum, geometry.nu[i]);
    }
    if (!std::isfinite(minimum)) throw std::invalid_argument("empty nonlinear support");

    const double peak = options.peak_depth > 0 ? options.peak_depth : geometry.q.k[peak_index];
    const auto rule = laguerre_rule(options.rank);
    const auto pair_nodes = branch_nodes(rule, peak, 2);
    const auto channels = radial_channels(geometry, support, minimum, maximum);
    std::vector<std::vector<Mask>> channel_masks(channels.size());
    for (std::size_t a = 0; a < channels.size(); ++a) {
        for (const auto& b : channels) {
            channel_masks[a].push_back(sum_support(geometry, channels[a].support, b.support));
        }
    }
    plan.terms.push_back(dimensional(
        solve_pairs(geometry, eta, channels, channel_masks, pair_nodes, 1, false),
        grid.depth, gravity));
    if (order == 2) return plan;

    const auto pair_mask = sum_support(geometry, support, support);
    const auto triple_mask = sum_support(geometry, pair_mask, support);
    const double shift2 = (minimum + max_frequency(geometry, pair_mask) / 2) / 2;
    const double shift3 = (minimum + max_frequency(geometry, triple_mask) / 3) / 2;
    const std::vector<Channel> inner_channel{{support, shift2}};
    const std::vector<std::vector<Mask>> inner_mask{{pair_mask}};
    auto third = zero_spectra(size, 1, false);
    for (const auto& node : branch_nodes(rule, peak, 3)) {
        const auto outer = damp(geometry, eta, support, node.tau, shift3);
        const auto first_state = physical_state(geometry, linear_spectra(geometry, outer), 1, true);
        const auto pair = solve_pairs(geometry, outer, inner_channel, inner_mask, pair_nodes, 2, true);
        const auto pair_state = physical_state(geometry, pair, 1);
        const auto sources = cubic_sources(first_state, pair_state);
        accumulate(geometry, sources, triple_mask, node, 3 * shift3, third, 1, false);
    }
    plan.terms.push_back(dimensional(std::move(third), grid.depth, gravity));
    return plan;
}

std::vector<Sample> horizontal_plane(const Plan& plan, double z, const Transform& fft) {
    validate_plan(plan);
    validate_point(plan.grid, {0, 0, z});
    Wavenumbers k(plan.grid);
    const auto size = k.k.size();
    std::vector<Sample> samples(size);
    for (std::size_t n = 0; n < plan.terms.size(); ++n) {
        std::array<Spectrum, 5> work;
        for (auto& field : work) field.resize(size);
        const auto& term = plan.terms[n];
        for (std::size_t i = 0; i < size; ++i) {
            const auto [vertical, derivative] = vertical_transfer(k.k[i], z, plan.grid.depth);
            const auto phi = term.phi[i] * vertical;
            work[0][i] = phi;
            work[1][i] = I * k.x[i] * phi;
            work[2][i] = I * k.y[i] * phi;
            work[3][i] = term.phi[i] * derivative;
            work[4][i] = -term.phi_t[i] * vertical;
        }
        for (auto& field : work) {
            field = fft(field, true);
            if (field.size() != size) throw std::invalid_argument("FFT returned the wrong size");
        }
        for (std::size_t i = 0; i < size; ++i) {
            auto& sample = samples[i];
            sample.terms[n] = {work[0][i].real(), work[1][i].real(), work[2][i].real(),
                               work[3][i].real(), work[4][i].real()};
            add(sample.total, sample.terms[n]);
        }
    }
    return samples;
}

std::vector<Sample> evaluate_points(const Plan& plan, const std::vector<Point>& points) {
    validate_plan(plan);
    Wavenumbers k(plan.grid);
    std::vector<std::size_t> active;
    for (std::size_t i = 0; i < k.k.size(); ++i) {
        if (std::any_of(plan.terms.begin(), plan.terms.end(), [i](const auto& term) {
            return term.phi[i] != Complex{} || term.phi_t[i] != Complex{};
        })) active.push_back(i);
    }
    const double norm = static_cast<double>(k.k.size());
    std::vector<Sample> samples(points.size());
    for (std::size_t j = 0; j < points.size(); ++j) {
        const auto point = points[j];
        validate_point(plan.grid, point);
        auto& sample = samples[j];
        for (const auto i : active) {
            const auto phase = std::exp(I * (k.x[i] * point.x + k.y[i] * point.y)) / norm;
            const auto [vertical, derivative] = vertical_transfer(k.k[i], point.z, plan.grid.depth);
            for (std::size_t n = 0; n < plan.terms.size(); ++n) {
                const auto& term = plan.terms[n];
                const auto phi = term.phi[i] * phase * vertical;
                add(sample.terms[n], {phi.real(), (I * k.x[i] * phi).real(),
                    (I * k.y[i] * phi).real(), (term.phi[i] * phase * derivative).real(),
                    (-term.phi_t[i] * phase * vertical).real()});
            }
        }
        for (std::size_t n = 0; n < plan.terms.size(); ++n) add(sample.total, sample.terms[n]);
    }
    return samples;
}

} // namespace green_laplace
