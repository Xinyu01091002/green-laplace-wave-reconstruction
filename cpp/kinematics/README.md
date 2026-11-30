# Green–Laplace water-column kinematics

Evaluate `phi`, `u`, `v`, `w` and the unsteady pressure contribution
`p = -d(phi)/dt` per unit density. Coordinates are in metres with the bed at
`-h` and the still water level at `0`. Each result includes the total and its
individual orders. The solver uses linear parent frequencies and the
first- to third-order positive pure-sum Green–Laplace graph, with separate
quadrature scales for the slow and fast branches. Hydrostatic pressure and
the quadratic Bernoulli contribution are outside this pressure output.

## MATLAB

From the repository root, build the MEX extension once with a
MATLAB-supported C++17 compiler. Run `mex -setup C++` first if MATLAB has no
selected compiler. The MEX uses MATLAB's `fft2` and `ifft2`.

```matlab
setup_green_laplace
build_gl_kinematics_mex

coeffs = gl_spectral_coefficients(3,g,h,a,b,kx,ky,0,0);
plan = gl_kinematics_plan(coeffs,Lx,Ly,Nx,Ny,t);
horizontal = gl_spectral_kinematics(plan,[-0.25*h,-0.5*h]);
section = gl_spectral_kinematics(plan,linspace(-h,0,80).',plan.x(1,:),0);
w33 = section.components.w33;
```

A depth vector returns horizontal planes with shape `[Ny,Nx,Nz]`. Supply
implicitly expandable `x`, `y` and `z` arrays for arbitrary sections or
points. Reuse the plan to evaluate more points at the same time. The optional
final argument to `gl_kinematics_plan` sets the nodes per quadrature branch
from 4 to 16, with a default of 8.

To test the extension after compiling it, run the following in MATLAB.

```matlab
addpath('tests')
test_gl_kinematics
```

## C++

The standalone library uses C++17. The bundled FFTW adapter requires the FFTW3
headers and library. A caller can also provide another complex 2-D FFT
through the `Transform` interface. The inverse transform must divide by
`Nx*Ny`. Grids are stored row-major with the x index varying fastest.

```sh
cmake -S cpp/kinematics -B build/kinematics -DCMAKE_BUILD_TYPE=Release
cmake --build build/kinematics
ctest --test-dir build/kinematics --output-on-failure
```

Link to the CMake target `gl_kinematics` and use the same transform for
building the plan and evaluating horizontal FFT planes.

```cpp
#include "fftw_transform.hpp"
#include "gl_kinematics.hpp"

// Inside the calling function:
using namespace green_laplace;
Grid grid{64, 48, Lx, Ly, h};
FftwTransform backend(grid.nx, grid.ny);
Transform fft = std::ref(backend);
std::vector<Mode> modes{{kx, ky, {a, b}}}; // one-sided elevation at t=0
Plan plan = make_plan(grid, modes, g, t, 3, fft);
auto plane = horizontal_plane(plan, -0.25 * h, fft);
auto section = evaluate_points(plan, {{x1, y1, z1}, {x2, y2, z2}});
double w33 = section.at(0).terms[2].w;
```

Use a separate FFTW adapter for each concurrent execution. `Options::rank`
controls the quadrature rank. The C++ and MATLAB regression tests compare
two cases with independent solutions. They check the finite-depth single-wave
Stokes potential and an isolated third-order three-wave interaction.
