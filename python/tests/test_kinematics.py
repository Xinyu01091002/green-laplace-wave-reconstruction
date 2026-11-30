import numpy as np
import pytest

from green_laplace import reconstruct_directional_field


def _grid(length, n=32):
    axis = np.arange(n) * length / n
    return np.meshgrid(axis, axis)


def test_stokes_kinematics_on_horizontal_and_vertical_planes():
    length = 2.0 * np.pi
    h = 1.5
    g = 9.81
    time = 0.27
    a = 0.06 + 0.02j
    kx, ky = 1.0, 1.0
    k = np.hypot(kx, ky)
    omega = np.sqrt(g * k * np.tanh(k * h))
    x, y = _grid(length)
    eta = (a * np.exp(1j * (kx * x + ky * y))).real
    result = reconstruct_directional_field(
        eta, lx=length, ly=length, depth=h, time=time, order=3, retain_kinematics=True
    )
    horizontal = result.kinematics([-0.2, -0.9, -h])
    vertical = result.kinematics(
        np.linspace(-h, 0.0, 5)[:, None], x=0.37, y=x[0] + 0.11
    )
    assert horizontal.phi.shape == (3, *eta.shape)
    assert vertical.phi.shape == (5, eta.shape[1])
    assert np.count_nonzero(horizontal.w[-1]) == 0

    # Finite-depth one-sided Stokes velocity-potential coefficients at z=0.
    sh = np.sinh(k * h)
    phi0 = (
        -1j * g * a / omega,
        -3j * omega * a**2 * np.cosh(2 * k * h) / (8 * sh**4),
        1j * omega * k * a**3 * (-11 + 2 * np.cosh(2 * k * h))
        * np.cosh(3 * k * h) / (64 * sh**7),
    )
    oblique = result.kinematics(
        -0.6 * h + 0.2 * h * x / length, x=x + 0.11, y=y + 0.31
    )
    for plane in (horizontal, vertical, oblique):
        for n, amplitude in enumerate(phi0, start=1):
            q = n * k
            phase = np.exp(1j * n * (kx * plane.x + ky * plane.y - omega * time))
            phi = amplitude * phase * np.cosh(q * (plane.z + h)) / np.cosh(q * h)
            expected = {
                "phi": phi.real,
                "u": (1j * n * kx * phi).real,
                "v": (1j * n * ky * phi).real,
                "w": (q * np.tanh(q * (plane.z + h)) * phi).real,
                "p": (1j * n * omega * phi).real,
            }
            for name, value in expected.items():
                np.testing.assert_allclose(
                    plane.components[f"{name}{n}{n}"], value, rtol=1e-8, atol=5e-12
                )


def test_distinct_three_wave_bulk_amplitude_and_time_derivatives():
    g, h, z, t = 9.81, 1.8, -0.37, 0.43
    length = 2.0 * np.pi / 0.4
    bins = np.array([[1, 0], [2, 1], [3, -2]])
    k = 0.4 * bins
    a = (0.12 + 0.03j, 0.09 - 0.04j, 0.08 + 0.02j)
    x, y = _grid(length)
    eta = sum((amp * np.exp(1j * (kx * x + ky * y))).real for amp, (kx, ky) in zip(a, k))

    options = dict(lx=length, ly=length, depth=h, order=3)
    result = reconstruct_directional_field(eta, **options, time=t, retain_kinematics=True)
    plane = result.kinematics(z)
    points = result.kinematics(z, x=x[::3, ::3], y=y[::3, ::3])
    surface_only = reconstruct_directional_field(eta, **options, time=t)
    np.testing.assert_array_equal(result.eta, surface_only.eta)
    np.testing.assert_array_equal(result.psi, surface_only.psi)

    for name in ("phi", "u", "v", "w", "p"):
        components = [plane.components[f"{name}{n}{n}"] for n in (1, 2, 3)]
        np.testing.assert_allclose(getattr(plane, name), sum(components), atol=2e-14)
        np.testing.assert_allclose(
            getattr(points, name), getattr(plane, name)[::3, ::3], atol=2e-14
        )

    # Independent finite-depth third-order boundary-condition solution.
    phi0 = -0.00016582623137774725 + 0.00230774838667365j
    q = np.linalg.norm(k.sum(axis=0))
    parent_k = np.linalg.norm(k, axis=1)
    omega = np.sqrt(g * parent_k * np.tanh(parent_k * h)).sum()
    ref = phi0 * np.cosh(q * (h + z)) / np.cosh(q * h)
    mx, my = bins.sum(axis=0)

    def coefficient(f):
        return 2.0 * np.fft.fft2(f)[my, mx] * np.exp(1j * omega * t) / f.size

    np.testing.assert_allclose(coefficient(plane.components["phi33"]), ref, rtol=5e-5)
    np.testing.assert_allclose(coefficient(plane.components["p33"]), 1j * omega * ref, rtol=5e-5)

    dt = 1.0e-4
    earlier, later = (
        reconstruct_directional_field(eta, **options, time=time, retain_kinematics=True)
        .kinematics(z)
        for time in (t - dt, t + dt)
    )
    for suffix in ("11", "22", "33"):
        fd = (earlier.components["phi" + suffix] - later.components["phi" + suffix]) / (2 * dt)
        pressure = plane.components["p" + suffix]
        assert np.linalg.norm(pressure - fd) / np.linalg.norm(pressure) < 1e-6


def test_kinematics_validates_coordinates_and_retention():
    x, _ = _grid(2.0 * np.pi)
    options = dict(lx=2.0 * np.pi, ly=2.0 * np.pi, depth=2.0, order=1)
    plain = reconstruct_directional_field(np.cos(x), **options)
    with pytest.raises(ValueError, match="retain_kinematics"):
        plain.kinematics(0.0)

    retained = reconstruct_directional_field(np.cos(x), **options, retain_kinematics=True)
    for z in (-2.01, 0.01, np.nan):
        with pytest.raises(ValueError):
            retained.kinematics(z)
    with pytest.raises(ValueError, match="both"):
        retained.kinematics(-1.0, x=0.0)
