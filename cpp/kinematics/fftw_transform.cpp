#include "fftw_transform.hpp"

#include <fftw3.h>

#include <limits>
#include <stdexcept>

namespace green_laplace {

struct FftwTransform::Impl {
    std::size_t size = 0;
    fftw_complex* input = nullptr;
    fftw_complex* output = nullptr;
    fftw_plan forward = nullptr;
    fftw_plan backward = nullptr;

    ~Impl() {
        if (forward) fftw_destroy_plan(forward);
        if (backward) fftw_destroy_plan(backward);
        fftw_free(input);
        fftw_free(output);
    }
};

FftwTransform::FftwTransform(std::size_t nx, std::size_t ny) : impl_(std::make_unique<Impl>()) {
    if (nx == 0 || ny == 0 || nx > std::numeric_limits<int>::max() ||
        ny > std::numeric_limits<int>::max() ||
        nx > std::numeric_limits<std::size_t>::max() / ny) {
        throw std::invalid_argument("invalid FFT dimensions");
    }
    auto& fft = *impl_;
    fft.size = nx * ny;
    fft.input = fftw_alloc_complex(fft.size);
    fft.output = fftw_alloc_complex(fft.size);
    if (!fft.input || !fft.output) throw std::runtime_error("could not allocate FFTW buffers");
    fft.forward = fftw_plan_dft_2d(static_cast<int>(ny), static_cast<int>(nx),
                                  fft.input, fft.output, FFTW_FORWARD, FFTW_ESTIMATE);
    fft.backward = fftw_plan_dft_2d(static_cast<int>(ny), static_cast<int>(nx),
                                   fft.input, fft.output, FFTW_BACKWARD, FFTW_ESTIMATE);
    if (!fft.forward || !fft.backward) throw std::runtime_error("could not plan FFTW transforms");
}

FftwTransform::~FftwTransform() = default;

Spectrum FftwTransform::operator()(const Spectrum& input, bool inverse) {
    auto& fft = *impl_;
    if (input.size() != fft.size) throw std::invalid_argument("FFT input has the wrong size");
    for (std::size_t i = 0; i < fft.size; ++i) {
        fft.input[i][0] = input[i].real();
        fft.input[i][1] = input[i].imag();
    }
    fftw_execute(inverse ? fft.backward : fft.forward);
    const double scale = inverse ? 1.0 / static_cast<double>(fft.size) : 1.0;
    Spectrum result(fft.size);
    for (std::size_t i = 0; i < fft.size; ++i) {
        result[i] = scale * Complex(fft.output[i][0], fft.output[i][1]);
    }
    return result;
}

} // namespace green_laplace
