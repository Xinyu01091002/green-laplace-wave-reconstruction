"""Evaluate retained flat-surface potential spectra within the water column."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray


Real = NDArray[np.float64]
Complex = NDArray[np.complex128]
_FIELD_NAMES = ("phi", "u", "v", "w", "p")


@dataclass(frozen=True)
class KinematicsResult:
    """Real kinematics with the unsteady pressure term p = -dphi/dt (m²/s²)."""

    x: Real
    y: Real
    z: Real
    phi: Real
    u: Real
    v: Real
    w: Real
    p: Real
    components: dict[str, Real]


@dataclass(frozen=True)
class FlatPotential:
    """Analytic FFT coefficients at z=0 for phi and its time derivative."""

    phi: Complex
    phi_t: Complex


@dataclass(frozen=True)
class KinematicsSpectra:
    depth: float
    kx: Real
    ky: Real
    terms: tuple[FlatPotential, ...]

    def evaluate(
        self, x: Real, y: Real, z: Real, *, fft_grid: bool
    ) -> KinematicsResult:
        if any(not np.all(np.isfinite(axis)) for axis in (x, y, z)):
            raise ValueError("kinematics coordinates must be finite")
        if np.any((z < -self.depth) | (z > 0)):
            raise ValueError("kinematics requires -depth <= z <= 0")

        totals = {name: np.zeros(z.shape, dtype=float) for name in _FIELD_NAMES}
        components: dict[str, Real] = {}
        if fft_grid:
            k = np.hypot(self.kx, self.ky)
            transfer, transfer_z = _vertical_transfer(k, z[..., :1, :1], self.depth)
        for order, term in enumerate(self.terms, start=1):
            if fft_grid:
                fields = self._evaluate_fft(term, transfer, transfer_z)
            else:
                fields = self._evaluate_points(term, x, y, z)
            for name, field in zip(_FIELD_NAMES, fields, strict=True):
                totals[name] += field
                components[f"{name}{order}{order}"] = field
        return KinematicsResult(x=x, y=y, z=z, components=components, **totals)

    def _evaluate_fft(
        self, term: FlatPotential, transfer: Real, transfer_z: Real
    ) -> tuple[Real, ...]:
        phi = transfer * term.phi
        return tuple(
            np.fft.ifft2(spectrum, axes=(-2, -1)).real
            for spectrum in (
                phi,
                1j * self.kx * phi,
                1j * self.ky * phi,
                transfer_z * term.phi,
                -transfer * term.phi_t,
            )
        )

    def _evaluate_points(
        self, term: FlatPotential, x: Real, y: Real, z: Real
    ) -> tuple[Real, ...]:
        active = (term.phi != 0.0) | (term.phi_t != 0.0)
        kx = self.kx[active]
        ky = self.ky[active]
        k = np.hypot(kx, ky)
        phi = term.phi[active] / term.phi.size
        phi_x = 1j * kx * phi
        phi_y = 1j * ky * phi
        pressure = -term.phi_t[active] / term.phi.size
        output = np.empty((5, z.size), dtype=float)
        # Bound the temporary point-by-mode arrays for arbitrary sections.
        chunk = max(1, 262_144 // max(1, k.size))
        for start in range(0, z.size, chunk):
            sl = slice(start, start + chunk)
            px = x.flat[sl][:, None]
            py = y.flat[sl][:, None]
            pz = z.flat[sl][:, None]
            phase = np.exp(1j * (kx * px + ky * py))
            transfer, transfer_z = _vertical_transfer(k, pz, self.depth)
            horizontal = phase * transfer
            output[0, sl] = (horizontal @ phi).real
            output[1, sl] = (horizontal @ phi_x).real
            output[2, sl] = (horizontal @ phi_y).real
            output[3, sl] = ((phase * transfer_z) @ phi).real
            output[4, sl] = (horizontal @ pressure).real
        return tuple(values.reshape(z.shape) for values in output)


def _vertical_transfer(k: Real, z: Real, depth: float) -> tuple[Real, Real]:
    # Factor out exp(k*depth) before forming cosh and sinh ratios.
    decay = np.exp(k * z) / (1.0 + np.exp(-2.0 * k * depth))
    reflected = -2.0 * k * (z + depth)
    return decay * (1.0 + np.exp(reflected)), -k * decay * np.expm1(reflected)
