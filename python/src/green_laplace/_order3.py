"""No-Stokes third-order directional spatial Green--Laplace graph."""

from __future__ import annotations

from typing import Any

import numpy as np
from numpy.typing import NDArray

from ._kinematics import FlatPotential
from ._spectral import suppress_fft_roundoff
from .quadrature import gauss_laguerre_rule


Complex = NDArray[np.complex128]
Real = NDArray[np.float64]


def green_laplace_order3(
    spectrum: Complex,
    qx: Real,
    qy: Real,
    *,
    inner_rank: int = 4,
    outer_rank: int = 4,
) -> tuple[Complex, Complex, dict[str, Any]]:
    result = _solve_order3(
        spectrum, qx, qy, inner_rank=inner_rank, outer_rank=outer_rank, bulk_only=False
    )
    assert isinstance(result, tuple)
    return result


def green_laplace_flat_order3(
    spectrum: Complex, qx: Real, qy: Real, *, rank: int
) -> FlatPotential:
    result = _solve_order3(
        spectrum, qx, qy, inner_rank=rank, outer_rank=rank, bulk_only=True
    )
    assert isinstance(result, FlatPotential)
    return result


def _solve_order3(
    spectrum: Complex,
    qx: Real,
    qy: Real,
    *,
    inner_rank: int,
    outer_rank: int,
    bulk_only: bool,
) -> tuple[Complex, Complex, dict[str, Any]] | FlatPotential:
    if not bulk_only and (
        inner_rank not in (4, 6, 8, 10, 12) or outer_rank not in (3, 4, 6, 8, 10)
    ):
        raise ValueError("unsupported inner or outer third-order GL rank")
    q = np.hypot(qx, qy)
    nu = np.sqrt(q * np.tanh(q))
    response_a = q * np.tanh(q)
    sqrt_a = np.sqrt(response_a)
    safe_nu = np.maximum(nu, np.finfo(float).tiny)
    threshold = 1.0e-13 * max(1.0, float(np.max(np.abs(spectrum))))
    support = np.abs(spectrum) > threshold
    if not np.any(support) or np.any(qx[support] <= 0) or np.any(q[support] <= 0.5):
        raise ValueError("third-order reconstruction requires strict-forward parent kh > 0.5")
    _assert_cubic_support_is_alias_safe(support)
    # Long-time quadrature can amplify roundoff in unoccupied parent bins.
    if bulk_only:
        spectrum = np.where(support, spectrum, 0.0)
    support_transform = np.fft.fft2(support.astype(float))
    pair_support = np.real(np.fft.ifft2(support_transform**2)) > 0.5
    triple_support = np.real(np.fft.ifft2(support_transform**3)) > 0.5

    minimum_parent_nu = float(np.min(nu[support]))
    inner_shift = 0.5 * (minimum_parent_nu + float(np.max(sqrt_a[pair_support])) / 2.0)
    outer_shift = 0.5 * (minimum_parent_nu + float(np.max(sqrt_a[triple_support])) / 3.0)
    support_amplitudes = np.abs(spectrum[support]) ** 2
    peak_flat = np.flatnonzero(support)[int(np.argmax(support_amplitudes))]
    peak_q = float(q.flat[peak_flat])
    peak_nu = np.sqrt(peak_q * np.tanh(peak_q))
    peak_nu2 = np.sqrt(2.0 * peak_q * np.tanh(2.0 * peak_q))
    peak_nu3 = np.sqrt(3.0 * peak_q * np.tanh(3.0 * peak_q))
    lambda2 = 2.0 * peak_nu - peak_nu2
    lambda3 = 3.0 * peak_nu - peak_nu3
    fast2 = 2.0 * peak_nu + peak_nu2 if bulk_only else None
    fast3 = 3.0 * peak_nu + peak_nu3 if bulk_only else None
    if lambda2 <= 0 or lambda3 <= 0:
        raise ValueError("invalid third-order Green--Laplace scales")
    inner_nodes, inner_weights = gauss_laguerre_rule(inner_rank)
    outer_nodes, outer_weights = gauss_laguerre_rule(outer_rank)
    multipliers = _multipliers(qx, qy, q, nu, response_a, safe_nu)

    eta_spectrum = np.zeros_like(spectrum)
    psi_spectrum = np.zeros_like(spectrum)
    flat_spectrum = np.zeros_like(spectrum) if bulk_only else None
    flat_t_spectrum = np.zeros_like(spectrum) if bulk_only else None
    for tau, cosh_factor, sinh_over_a, coefficient in _resolvent_nodes(
        outer_nodes, outer_weights, lambda3, fast3, sqrt_a, triple_support, 3.0 * outer_shift
    ):
        damped = spectrum * np.exp(-tau * (nu - outer_shift))
        first = _first_order_state(damped, multipliers)
        pair, pair_t = _inner_pair_fields(
            damped,
            response_a,
            sqrt_a,
            multipliers,
            pair_support,
            inner_nodes,
            inner_weights,
            lambda2,
            inner_shift,
            retain_kinematics=bulk_only,
            fast_scale=fast2,
        )

        forcing_k_pair, forcing_d_pair = _pair_forcing(first, pair)
        forcing_k_direct, forcing_d_direct = _direct_forcing(first, first, first)
        forcing_k = forcing_k_direct / 4.0 + forcing_k_pair / 2.0
        forcing_d = forcing_d_direct / 4.0 + forcing_d_pair / 2.0
        forcing_k_spectrum = np.fft.fft2(forcing_k)
        forcing_d_spectrum = np.fft.fft2(forcing_d)
        forcing_k_spectrum[~triple_support] = 0.0
        forcing_d_spectrum[~triple_support] = 0.0
        forcing_k_spectrum = suppress_fft_roundoff(forcing_k_spectrum, triple_support)
        forcing_d_spectrum = suppress_fft_roundoff(forcing_d_spectrum, triple_support)

        if flat_spectrum is not None and flat_t_spectrum is not None and pair_t is not None:
            flat_spectrum += coefficient * (
                -1j * cosh_factor * forcing_d_spectrum - sinh_over_a * forcing_k_spectrum
            )
            first_t = _first_order_state(-1j * nu * damped, multipliers)
            kt_pair, dt_pair = _pair_forcing(first_t, pair)
            kt_second, dt_second = _pair_forcing(first, pair_t)
            kt1, dt1 = _direct_forcing(first_t, first, first)
            kt2, dt2 = _direct_forcing(first, first_t, first)
            kt3, dt3 = _direct_forcing(first, first, first_t)
            kt = np.fft.fft2((kt_pair + kt_second) / 2.0 + (kt1 + kt2 + kt3) / 4.0)
            dt = np.fft.fft2((dt_pair + dt_second) / 2.0 + (dt1 + dt2 + dt3) / 4.0)
            for forcing in (kt, dt):
                forcing[~triple_support] = 0.0
            kt = suppress_fft_roundoff(kt, triple_support)
            dt = suppress_fft_roundoff(dt, triple_support)
            flat_t_spectrum += coefficient * (-1j * cosh_factor * dt - sinh_over_a * kt)
            continue

        contact, contact_t = _surface_taylor_contact(first, pair)
        contact_spectrum = np.fft.fft2(contact)
        contact_t_spectrum = np.fft.fft2(contact_t)
        contact_spectrum[~triple_support] = 0.0
        contact_t_spectrum[~triple_support] = 0.0
        contact_spectrum = suppress_fft_roundoff(contact_spectrum, triple_support)
        contact_t_spectrum = suppress_fft_roundoff(contact_t_spectrum, triple_support)
        forcing_k_psi = suppress_fft_roundoff(
            forcing_k_spectrum + response_a * contact_spectrum, triple_support
        )
        forcing_d_psi = suppress_fft_roundoff(
            forcing_d_spectrum - contact_t_spectrum, triple_support
        )

        eta_spectrum += coefficient * (
            response_a * sinh_over_a * forcing_d_spectrum
            - 1j * cosh_factor * forcing_k_spectrum
        )
        psi_spectrum += coefficient * (
            -1j * cosh_factor * forcing_d_psi - sinh_over_a * forcing_k_psi
        )

    if flat_spectrum is not None and flat_t_spectrum is not None:
        return FlatPotential(flat_spectrum, flat_t_spectrum)
    eta_spectrum[~triple_support] = 0.0
    psi_spectrum[~triple_support] = 0.0
    return np.fft.ifft2(eta_spectrum), np.fft.ifft2(psi_spectrum), {
        "implementation": "nested-no-stokes-green-laplace-order3",
        "inner_quadrature_rank": inner_rank,
        "outer_quadrature_rank": outer_rank,
        "inner_scale": float(lambda2),
        "outer_scale": float(lambda3),
        "inner_balance_shift": inner_shift,
        "outer_balance_shift": outer_shift,
        "interaction_enumeration": False,
    }


def _resolvent_nodes(nodes, weights, scale, fast_scale, sqrt_a, support, shift):
    """Yield quadrature factors for the cosh and sinh resolvents."""
    active = sqrt_a[support]
    if fast_scale is None:
        for node, weight in zip(nodes, weights, strict=True):
            tau = node / scale
            cosh_factor = np.zeros_like(sqrt_a)
            sinh_over_a = np.zeros_like(sqrt_a)
            cosh_factor[support] = np.cosh(active * tau)
            sinh_over_a[support] = np.sinh(active * tau) / active
            coefficient = weight * np.exp(node) / scale * np.exp(-shift * tau)
            yield tau, cosh_factor, sinh_over_a, coefficient
        return

    for sign, branch_scale in ((1.0, scale), (-1.0, fast_scale)):
        for node, weight in zip(nodes, weights, strict=True):
            tau = node / branch_scale
            cosh_factor = np.zeros_like(sqrt_a)
            sinh_over_a = np.zeros_like(sqrt_a)
            cosh_factor[support] = np.exp((sign * active - shift) * tau)
            sinh_over_a[support] = sign * cosh_factor[support] / active
            yield tau, cosh_factor, sinh_over_a, 0.5 * weight * np.exp(node) / branch_scale


def _pair_forcing(first, pair):
    kinematic = (
        first["phix"] * pair["etax"]
        + first["phiy"] * pair["etay"]
        + pair["phix"] * first["etax"]
        + pair["phiy"] * first["etay"]
        - first["eta"] * pair["phizz"]
        - pair["eta"] * first["phizz"]
    )
    dynamic = (
        first["eta"] * pair["phitz"]
        + pair["eta"] * first["phitz"]
        + first["phix"] * pair["phix"]
        + first["phiy"] * pair["phiy"]
        + first["phiz"] * pair["phiz"]
    )
    return kinematic, dynamic


def _direct_forcing(a, b, c):
    kinematic = a["eta"] * (
        b["phixz"] * c["etax"] + b["phiyz"] * c["etay"]
    ) - 0.5 * (a["eta"] * b["eta"]) * c["phizzz"]
    dynamic = 0.5 * (a["eta"] * b["eta"]) * c["phitzz"] + a["eta"] * (
        b["phix"] * c["phixz"] + b["phiy"] * c["phiyz"] + b["phiz"] * c["phizz"]
    )
    return kinematic, dynamic


def _multipliers(qx: Real, qy: Real, q: Real, nu: Real, a: Real, safe_nu: Real):
    q2 = q**2
    return {
        "qx": qx,
        "qy": qy,
        "q2": q2,
        "nu": nu,
        "nu2": nu**2,
        "nu3": nu**3,
        "dx": 1j * qx,
        "dy": 1j * qy,
        "qx_over_nu": qx / safe_nu,
        "qy_over_nu": qy / safe_nu,
        "q2_over_nu": q2 / safe_nu,
        "minus_i_nu": -1j * nu,
        "nu_qx": nu * qx,
        "nu_qy": nu * qy,
        "minus_i_q2_over_nu": -1j * q2 / safe_nu,
        "minus_i_q2_nu": -1j * q2 * nu,
        "minus_a": -a,
        "minus_q2": -q2,
    }


def _first_order_state(spectrum: Complex, m) -> dict[str, Complex]:
    state = {
        "eta": np.fft.ifft2(spectrum),
        "etax": np.fft.ifft2(m["dx"] * spectrum),
        "etay": np.fft.ifft2(m["dy"] * spectrum),
        "phix": np.fft.ifft2(m["qx_over_nu"] * spectrum),
        "phiy": np.fft.ifft2(m["qy_over_nu"] * spectrum),
        "phiz": np.fft.ifft2(m["minus_i_nu"] * spectrum),
        "phixz": np.fft.ifft2(m["nu_qx"] * spectrum),
        "phiyz": np.fft.ifft2(m["nu_qy"] * spectrum),
        "phizz": np.fft.ifft2(m["minus_i_q2_over_nu"] * spectrum),
        "phizzz": np.fft.ifft2(m["minus_i_q2_nu"] * spectrum),
        "phitz": np.fft.ifft2(m["minus_a"] * spectrum),
        "phitzz": np.fft.ifft2(m["minus_q2"] * spectrum),
    }
    state["eta_t"] = state["phiz"]
    state["phiz_t"] = state["phitz"]
    state["phizz_t"] = state["phitzz"]
    return state


def _inner_pair_fields(
    spectrum: Complex,
    response_a: Real,
    sqrt_a: Real,
    m,
    output_support: NDArray[np.bool_],
    nodes: Real,
    weights: Real,
    scale: float,
    shift: float,
    *,
    retain_kinematics: bool,
    fast_scale: float | None,
) -> tuple[dict[str, Complex], dict[str, Complex] | None]:
    eta_spectrum = np.zeros_like(spectrum)
    eta_t_spectrum = np.zeros_like(spectrum)
    phi_spectrum = np.zeros_like(spectrum)
    phi_t_spectrum = np.zeros_like(spectrum)
    phi_tt_spectrum = np.zeros_like(spectrum) if retain_kinematics else None
    for tau, cosh_factor, sinh_over_a, coefficient in _resolvent_nodes(
        nodes, weights, scale, fast_scale, sqrt_a, output_support, 2.0 * shift
    ):
        coefficient /= 4.0
        damped = spectrum * np.exp(-tau * (m["nu"] - shift))
        v = np.fft.ifft2(damped)
        v_nu = np.fft.ifft2(damped * m["nu"])
        v_nu2 = np.fft.ifft2(damped * m["nu2"])
        v_nu3 = np.fft.ifft2(damped * m["nu3"])
        hx = np.fft.ifft2(damped * m["qx_over_nu"])
        hy = np.fft.ifft2(damped * m["qy_over_nu"])
        jx = np.fft.ifft2(damped * m["qx"])
        jy = np.fft.ifft2(damped * m["qy"])
        radial = np.fft.ifft2(damped * m["q2_over_nu"])
        q2_field = np.fft.ifft2(damped * m["q2"])
        nu_jx = np.fft.ifft2(damped * m["nu_qx"])
        nu_jy = np.fft.ifft2(damped * m["nu_qy"])
        source_d = 2.0 * v * v_nu2 + v_nu**2 - hx**2 - hy**2
        source_k = 2.0 * v * radial + 2.0 * (hx * jx + hy * jy)
        source_d_t = 2.0 * v * v_nu3 + 4.0 * v_nu * v_nu2 - 2.0 * hx * jx - 2.0 * hy * jy
        source_k_t = 2.0 * (v_nu * radial + v * q2_field) + 2.0 * (
            jx**2 + hx * nu_jx + jy**2 + hy * nu_jy
        )
        sd, sk, sd_t, sk_t = (
            np.fft.fft2(source_d),
            np.fft.fft2(source_k),
            np.fft.fft2(source_d_t),
            np.fft.fft2(source_k_t),
        )
        for item in (sd, sk, sd_t, sk_t):
            item[~output_support] = 0.0
        sd = suppress_fft_roundoff(sd, output_support)
        sk = suppress_fft_roundoff(sk, output_support)
        sd_t = suppress_fft_roundoff(sd_t, output_support)
        sk_t = suppress_fft_roundoff(sk_t, output_support)
        eta_spectrum += coefficient * (-response_a * sinh_over_a * sd + cosh_factor * sk)
        eta_t_spectrum -= 1j * coefficient * (
            -response_a * sinh_over_a * sd_t + cosh_factor * sk_t
        )
        phi_spectrum += 1j * coefficient * (cosh_factor * sd - sinh_over_a * sk)
        phi_t_spectrum += coefficient * (cosh_factor * sd_t - sinh_over_a * sk_t)

        if phi_tt_spectrum is not None:
            # These sources carry the squared sum frequency; (-i)**2 = -1.
            v_nu4 = np.fft.ifft2(damped * m["nu2"] ** 2)
            q2_nu = np.fft.ifft2(damped * m["q2"] * m["nu"])
            nu2_jx = np.fft.ifft2(damped * m["nu2"] * m["qx"])
            nu2_jy = np.fft.ifft2(damped * m["nu2"] * m["qy"])
            sd_tt = np.fft.fft2(
                2.0 * v * v_nu4 + 6.0 * v_nu * v_nu3 + 4.0 * v_nu2**2
                - 2.0 * (jx**2 + hx * nu_jx + jy**2 + hy * nu_jy)
            )
            sk_tt = np.fft.fft2(
                2.0 * (v_nu2 * radial + 2.0 * v_nu * q2_field + v * q2_nu)
                + 2.0 * (3.0 * jx * nu_jx + hx * nu2_jx + 3.0 * jy * nu_jy + hy * nu2_jy)
            )
            for forcing in (sd_tt, sk_tt):
                forcing[~output_support] = 0.0
            sd_tt = suppress_fft_roundoff(sd_tt, output_support)
            sk_tt = suppress_fft_roundoff(sk_tt, output_support)
            phi_tt_spectrum -= 1j * coefficient * (
                cosh_factor * sd_tt - sinh_over_a * sk_tt
            )

    for item in (eta_spectrum, eta_t_spectrum, phi_spectrum, phi_t_spectrum):
        item[~output_support] = 0.0
    eta_t_spectrum = suppress_fft_roundoff(eta_t_spectrum, output_support)
    pair = _pair_state(eta_spectrum, phi_spectrum, phi_t_spectrum, m, response_a)
    pair["eta_t"] = np.fft.ifft2(eta_t_spectrum)
    pair["phiz_t"] = pair["phitz"]
    pair_t = None
    if phi_tt_spectrum is not None:
        pair_t = _pair_state(eta_t_spectrum, phi_t_spectrum, phi_tt_spectrum, m, response_a)
    return pair, pair_t


def _pair_state(eta_spectrum, phi_spectrum, phi_t_spectrum, m, response_a):
    return {
        "eta": np.fft.ifft2(eta_spectrum),
        "etax": np.fft.ifft2(m["dx"] * eta_spectrum),
        "etay": np.fft.ifft2(m["dy"] * eta_spectrum),
        "phix": np.fft.ifft2(m["dx"] * phi_spectrum),
        "phiy": np.fft.ifft2(m["dy"] * phi_spectrum),
        "phiz": np.fft.ifft2(response_a * phi_spectrum),
        "phizz": np.fft.ifft2(m["q2"] * phi_spectrum),
        "phitz": np.fft.ifft2(response_a * phi_t_spectrum),
    }


def _surface_taylor_contact(first, pair) -> tuple[Complex, Complex]:
    contact = (
        0.5 * first["eta"] * pair["phiz"]
        + 0.5 * pair["eta"] * first["phiz"]
        + 0.125 * first["eta"] ** 2 * first["phizz"]
    )
    contact_t = (
        0.5 * (first["eta_t"] * pair["phiz"] + first["eta"] * pair["phiz_t"])
        + 0.5 * (pair["eta_t"] * first["phiz"] + pair["eta"] * first["phiz_t"])
        + 0.25 * first["eta"] * first["eta_t"] * first["phizz"]
        + 0.125 * first["eta"] ** 2 * first["phizz_t"]
    )
    return contact, contact_t


def _assert_cubic_support_is_alias_safe(support: NDArray[np.bool_]) -> None:
    ny, nx = support.shape
    mx, my = np.meshgrid(np.fft.fftfreq(nx) * nx, np.fft.fftfreq(ny) * ny)
    if np.max(3.0 * np.abs(mx[support])) >= nx / 2.0 or np.max(
        3.0 * np.abs(my[support])
    ) >= ny / 2.0:
        raise ValueError("cubic output support reaches a Nyquist boundary")

