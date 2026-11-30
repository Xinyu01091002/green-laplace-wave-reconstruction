#include "gl_kinematics.hpp"
#include "mex.h"

#include <climits>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>

using namespace green_laplace;

namespace {

struct MatlabDelete {
    void operator()(mxArray* array) const { if (array) mxDestroyArray(array); }
};
using MatlabArray = std::unique_ptr<mxArray, MatlabDelete>;

double scalar(const mxArray* value) {
    if (!value || !mxIsDouble(value) || mxIsComplex(value) || mxGetNumberOfElements(value) != 1) {
        throw std::invalid_argument("expected a real double scalar");
    }
    return mxGetScalar(value);
}

int integer(const mxArray* value) {
    const double n = scalar(value);
    if (!std::isfinite(n) || n < 0 || n > INT_MAX || n != std::floor(n)) {
        throw std::invalid_argument("expected a nonnegative integer scalar");
    }
    return static_cast<int>(n);
}

const mxArray* field(const mxArray* value, const char* name) {
    const auto* output = mxGetField(value, 0, name);
    if (!output) throw std::invalid_argument(std::string("missing coefficients field ") + name);
    return output;
}

MatlabArray to_matlab(const Grid& grid, const Spectrum& input) {
    MatlabArray result(mxCreateDoubleMatrix(grid.ny, grid.nx, mxCOMPLEX));
    auto* values = mxGetComplexDoubles(result.get());
    for (std::size_t y = 0; y < grid.ny; ++y) {
        for (std::size_t x = 0; x < grid.nx; ++x) {
            const auto value = input[y * grid.nx + x];
            values[x * grid.ny + y] = {value.real(), value.imag()};
        }
    }
    return result;
}

Spectrum matlab_fft(const Grid& grid, const Spectrum& input, bool inverse) {
    const auto array = to_matlab(grid, input);
    mxArray* raw_result = nullptr;
    mxArray* argument = array.get();
    MatlabArray failure(mexCallMATLABWithTrap(1, &raw_result, 1, &argument, inverse ? "ifft2" : "fft2"));
    MatlabArray result(raw_result);
    if (failure || !result) throw std::runtime_error("MATLAB FFT call failed");
    Spectrum output(input.size());
    const auto* complex = mxIsComplex(result.get()) ? mxGetComplexDoubles(result.get()) : nullptr;
    const auto* real = complex ? nullptr : mxGetDoubles(result.get());
    for (std::size_t y = 0; y < grid.ny; ++y) {
        for (std::size_t x = 0; x < grid.nx; ++x) {
            const auto i = x * grid.ny + y;
            output[y * grid.nx + x] = complex ? Complex(complex[i].real, complex[i].imag)
                                              : Complex(real[i], 0);
        }
    }
    return output;
}

std::vector<Mode> read_modes(const mxArray* coeffs) {
    const char* names[] = {"a", "b", "kx", "ky"};
    const auto size = mxGetNumberOfElements(field(coeffs, names[0]));
    const double* arrays[4];
    for (int i = 0; i < 4; ++i) {
        const auto* value = field(coeffs, names[i]);
        if (!mxIsDouble(value) || mxIsSparse(value) || mxIsComplex(value) ||
            mxGetNumberOfElements(value) != size) {
            throw std::invalid_argument("coefficient arrays must be full real vectors of equal size");
        }
        arrays[i] = mxGetDoubles(value);
    }
    std::vector<Mode> modes;
    modes.reserve(size);
    for (std::size_t i = 0; i < size; ++i) {
        modes.push_back({arrays[2][i], arrays[3][i], {arrays[0][i], arrays[1][i]}});
    }
    return modes;
}

} // namespace

void mexFunction(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    try {
        if (nlhs != 2 || nrhs != 7 || !mxIsStruct(prhs[0]) || mxGetNumberOfElements(prhs[0]) != 1) {
            throw std::invalid_argument("use the gl_kinematics_plan MATLAB entry point");
        }
        const auto* coeffs = prhs[0];
        const Grid grid{static_cast<std::size_t>(integer(prhs[3])),
                        static_cast<std::size_t>(integer(prhs[4])), scalar(prhs[1]), scalar(prhs[2]),
                        scalar(field(coeffs, "h"))};
        const Transform fft = [&grid](const Spectrum& values, bool inverse) {
            return matlab_fft(grid, values, inverse);
        };
        const auto* options = field(coeffs, "options");
        const Options controls{
            integer(prhs[6]), scalar(field(options, "grid_tolerance")),
            mxIsLogicalScalarTrue(field(options, "allow_below_model_parent_domain")),
            scalar(field(coeffs, "peak_depth"))};
        const auto plan = make_plan(
            grid, read_modes(coeffs), scalar(field(coeffs, "g")), scalar(prhs[5]),
            integer(field(coeffs, "order")), fft, controls);
        MatlabArray phi(mxCreateCellMatrix(1, plan.terms.size()));
        MatlabArray phi_t(mxCreateCellMatrix(1, plan.terms.size()));
        for (std::size_t i = 0; i < plan.terms.size(); ++i) {
            mxSetCell(phi.get(), i, to_matlab(grid, plan.terms[i].phi).release());
            mxSetCell(phi_t.get(), i, to_matlab(grid, plan.terms[i].phi_t).release());
        }
        plhs[0] = phi.release();
        plhs[1] = phi_t.release();
    } catch (const std::exception& error) {
        mexErrMsgIdAndTxt("green_laplace:Kinematics", "%s", error.what());
    }
}
