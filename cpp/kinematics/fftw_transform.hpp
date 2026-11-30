#pragma once

#include "gl_kinematics.hpp"

#include <memory>

namespace green_laplace {

class FftwTransform {
public:
    FftwTransform(std::size_t nx, std::size_t ny);
    ~FftwTransform();
    FftwTransform(const FftwTransform&) = delete;
    FftwTransform& operator=(const FftwTransform&) = delete;
    Spectrum operator()(const Spectrum& input, bool inverse);

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace green_laplace
