"""ENAQT in spin language: polarisation hopping along a chain of nuclear spins.

Here a "site" is a nuclear spin and the excitation is one flipped spin
(``|1>``) in a chain of unflipped ones.  A flip-flop (XY) coupling moves
the flip to a neighbour, the chemical-shift offsets are the site energies,
T2-type dephasing is the noise, and a fast-relaxing spin at the end of the
chain is the trap.  In NMR the flip-flop term comes from strong homonuclear
coupling or from a recoupling pulse train, and a fast-relaxing end spin
(for example one next to a paramagnetic centre) plays the sink.

In the one-flip sector this model is exactly the Lindblad model of
:mod:`enaqt.core`, so :func:`spin_chain_yield` must agree with
``enaqt.core.analytical_yield``.  It is computed independently: the full
``2^N`` spin Hilbert space, time-integrated with a matrix exponential, rather
than one linear solve in the one-excitation space.

Units follow :mod:`enaqt.core`: energies and rates in units of the hopping
``Delta`` (``hbar = 1``).
"""

from __future__ import annotations

from typing import List, Sequence, Tuple, Union

import numpy as np
import scipy.sparse as sp
from scipy.linalg import expm

from .spins import NUM, SIGMA_DOWN, SIGMA_UP, embed, lindbladian, vec

FloatArray = Union[Sequence[float], np.ndarray]


def spin_chain_hamiltonian(site_energies: "FloatArray", hopping: float) -> np.ndarray:
    """``H = sum_k e_k n_k + Delta sum_k (c+_k c_{k+1} + h.c.)`` on ``2^N`` states."""
    n = len(site_energies)
    d = 2**n
    H = np.zeros((d, d), dtype=complex)
    for k, e in enumerate(site_energies):
        H += e * embed(NUM, k, n)
    for k in range(n - 1):
        hop = embed(SIGMA_DOWN, k, n) @ embed(SIGMA_UP, k + 1, n)
        H += hopping * (hop + hop.conj().T)
    return H


def spin_chain_liouvillian(
    site_energies: "FloatArray",
    hopping: float,
    dephasing: float,
    sink_rate: float,
    loss_rate: float,
) -> sp.csr_matrix:
    """Lindbladian with dephasing ``sqrt(g) n_k``, trap ``sqrt(kappa) c_N``
    on the last spin and loss ``sqrt(Gamma) c_k`` on every spin."""
    n = len(site_energies)
    H = spin_chain_hamiltonian(site_energies, hopping)
    c_ops: List[np.ndarray] = []
    for k in range(n):
        if dephasing > 0:
            c_ops.append(np.sqrt(dephasing) * embed(NUM, k, n))
        if loss_rate > 0:
            c_ops.append(np.sqrt(loss_rate) * embed(SIGMA_UP, k, n))
    if sink_rate > 0:
        c_ops.append(np.sqrt(sink_rate) * embed(SIGMA_UP, n - 1, n))
    return lindbladian(H, c_ops)


def spin_chain_yield(
    site_energies: "FloatArray",
    hopping: float,
    dephasing: float,
    sink_rate: float,
    loss_rate: float,
    tol: float = 1e-10,
    t_start: float = 50.0,
    t_max: float = 1e8,
) -> float:
    """Fraction of the flip, started on spin 0, that the end-spin trap catches.

    ``yield = kappa * integral_0^inf <n_N>(t) dt``.  The integral and the
    final state come from one exponential of the augmented generator
    ``[[L, rho0], [0, 0]]``; the horizon doubles until the flip left in the
    chain is below ``tol``.
    """
    n = len(site_energies)
    d = 2**n
    if loss_rate <= 0 and sink_rate <= 0:
        raise ValueError("need a sink or a loss channel for a finite yield")
    L = spin_chain_liouvillian(site_energies, hopping, dephasing, sink_rate, loss_rate)
    D = d * d
    rho0 = np.zeros((d, d), dtype=complex)
    start = 1 << (n - 1)  # spin 0 flipped: |10...0>
    rho0[start, start] = 1.0
    aug = np.zeros((D + 1, D + 1), dtype=complex)
    aug[:D, :D] = L.toarray()
    aug[:D, D] = vec(rho0)
    n_total = sum(embed(NUM, k, n) for k in range(n))
    n_last = embed(NUM, n - 1, n)
    obs_total = vec(np.asarray(n_total).T)
    obs_last = vec(n_last.T)
    T = t_start
    while True:
        E = expm(aug * T)
        rho_T = E[:D, :D] @ aug[:D, D]
        integral = E[:D, D]
        left = float(np.real(obs_total @ rho_T))
        if left < tol or T >= t_max:
            return float(sink_rate * np.real(obs_last @ integral))
        T *= 4.0


def funnel_energies(n: int, bias: float) -> np.ndarray:
    """Linear funnel from ``+bias/2`` to ``-bias/2``, as in ``enaqt.core``."""
    if n < 2:
        raise ValueError("n must be at least 2")
    return np.linspace(bias / 2.0, -bias / 2.0, n)


def transport_sweep(
    n: int,
    bias: float,
    rates: "FloatArray",
    hopping: float = 1.0,
    sink_rate: float = 0.1,
    loss_rate: float = 0.01,
) -> Tuple[np.ndarray, np.ndarray]:
    """Trapping yield of an ``n``-spin funnel against the dephasing rate.

    Defaults are the paper's rates (``kappa = 0.1``, ``Gamma = 0.01``).
    """
    energies = funnel_energies(n, bias)
    rates_arr = np.asarray(rates, dtype=float)
    eta = np.array(
        [
            spin_chain_yield(energies, hopping, g, sink_rate, loss_rate)
            for g in rates_arr
        ]
    )
    return rates_arr, eta
