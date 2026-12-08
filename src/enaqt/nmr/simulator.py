"""Pulse-level simulator of a small NMR quantum computer.

The register starts in the pseudo-pure state ``|00...0>``.  (A real NMR
sample starts in a thermal state with a polarisation of about 1e-5; standard
averaging tricks turn its deviation from the identity into a pseudo-pure
state, and every signal is then scaled by that tiny factor.  The shapes of
the spectra and the logic of the algorithms are the same.)

What happens to the state:

* ``pulse``: hard RF pulses, instantaneous and selective, about any axis in
  the xy-plane.  ``pulse_error`` scales every flip angle to mimic a
  mis-calibrated amplifier.
* ``delay``: free evolution under the chemical-shift offsets and J couplings
  with T1, T2 and extra dephasing, by the exact Lindblad propagator.
* ``zz`` / ``cz`` / ``cnot``: two-qubit gates built the way NMR builds them,
  from a J-coupling delay wrapped in refocusing pi pulses (a Walsh decoupling
  pattern) so that only the chosen coupling acts.  Noise acts throughout.
* ``fid`` / ``spectrum`` / ``readout``: the signal the coil would see, its
  Fourier transform, and the standard NMR readout of a qubit from the sign of
  its lines after a 90-degree pulse.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Tuple, Union

import numpy as np
import scipy.sparse as sp
from scipy.linalg import expm
from scipy.sparse.linalg import expm_multiply

from .spins import (
    SIGMA_UP,
    SpinSystem,
    embed,
    rotation,
    unvec,
    vec,
)

Spins = Union[int, Iterable[int]]

#: Above this Liouville-space size, delays use sparse ``expm_multiply``
#: instead of a cached dense propagator.
_DENSE_LIMIT = 1024


def _as_list(spins: Spins) -> List[int]:
    if isinstance(spins, (int, np.integer)):
        return [int(spins)]
    return [int(s) for s in spins]


def walsh_signs(n_intervals: int, index: int) -> np.ndarray:
    """Row ``index`` of the Sylvester Hadamard matrix of size ``n_intervals``.

    Rows with ``index > 0`` average to zero, and the product of rows ``a`` and
    ``b`` is row ``a xor b``, so two different non-zero rows are orthogonal.
    """
    if n_intervals < 1 or n_intervals & (n_intervals - 1):
        raise ValueError("n_intervals must be a power of two")
    if not 0 <= index < n_intervals:
        raise ValueError("index out of range")
    m = np.arange(n_intervals)
    bits = np.array([bin(int(index) & int(i)).count("1") for i in m])
    return np.where(bits % 2 == 0, 1, -1)


@dataclass
class Line:
    """One line of a readout spectrum."""

    partner_bits: str
    frequency_hz: float
    amplitude: float

    @property
    def state(self) -> str:
        """``"0"`` for a positive (absorptive) line, ``"1"`` for a negative one."""
        return "0" if self.amplitude >= 0 else "1"


@dataclass
class Readout:
    """Result of reading one qubit the NMR way."""

    spin: int
    times: np.ndarray
    fid: np.ndarray
    freqs: np.ndarray
    spectrum: np.ndarray
    lines: List[Line]

    @property
    def polarization(self) -> float:
        """Sum of line amplitudes: ``P(spin=0) - P(spin=1)``."""
        return float(sum(line.amplitude for line in self.lines))

    @property
    def bit(self) -> str:
        """Most likely value of the qubit, from the sign of its lines."""
        return "0" if self.polarization >= 0 else "1"


class NMRSimulator:
    """Density-matrix simulator driven by NMR pulses and delays.

    Args:
        system: The spin system (offsets, J couplings, relaxation).
        pulse_error: Fractional flip-angle error applied to every pulse.
    """

    def __init__(self, system: SpinSystem, pulse_error: float = 0.0) -> None:
        self.system = system
        self.n = system.n_spins
        self.dim = system.dim
        self.pulse_error = float(pulse_error)
        self._L = system.liouvillian()
        self._prop_cache: Dict[float, np.ndarray] = {}
        self.time = 0.0
        self.log: List[str] = []
        self.rho = np.zeros((self.dim, self.dim), dtype=complex)
        self.reset()

    # ----------------------------------------------------------------- state

    def reset(self, bits: Optional[str] = None) -> None:
        """Prepare the pseudo-pure basis state ``|bits>`` (default all zeros)."""
        bits = "0" * self.n if bits is None else bits
        if len(bits) != self.n or set(bits) - {"0", "1"}:
            raise ValueError(f"bits must be {self.n} characters of 0 and 1")
        idx = int(bits, 2)
        self.rho = np.zeros((self.dim, self.dim), dtype=complex)
        self.rho[idx, idx] = 1.0
        self.time = 0.0
        self.log = [f"prepare |{bits}>"]

    def copy(self) -> "NMRSimulator":
        """Independent copy sharing the cached propagators."""
        other = NMRSimulator.__new__(NMRSimulator)
        other.system = self.system
        other.n = self.n
        other.dim = self.dim
        other.pulse_error = self.pulse_error
        other._L = self._L
        other._prop_cache = self._prop_cache
        other.time = self.time
        other.log = list(self.log)
        other.rho = self.rho.copy()
        return other

    def populations(self) -> np.ndarray:
        """Diagonal of the density matrix, as real probabilities."""
        return np.real(np.diag(self.rho)).copy()

    def probability(self, bits: str) -> float:
        """Population of basis state ``|bits>``."""
        return float(np.real(self.rho[int(bits, 2), int(bits, 2)]))

    def fidelity(self, psi: np.ndarray) -> float:
        """``<psi| rho |psi>`` for a normalised state vector ``psi``."""
        psi = np.asarray(psi, dtype=complex)
        return float(np.real(np.conj(psi) @ self.rho @ psi))

    def purity(self) -> float:
        return float(np.real(np.trace(self.rho @ self.rho)))

    # ---------------------------------------------------------------- pulses

    def apply_unitary(self, U: np.ndarray) -> None:
        self.rho = U @ self.rho @ U.conj().T

    def pulse(self, spins: Spins, angle_deg: float, phase_deg: float = 0.0) -> None:
        """Hard pulse of ``angle_deg`` about axis ``phase_deg`` on ``spins``.

        Phase 0 is +x, 90 is +y, 180 is -x, 270 is -y.
        """
        targets = _as_list(spins)
        angle = np.deg2rad(angle_deg) * (1.0 + self.pulse_error)
        R = rotation(angle, np.deg2rad(phase_deg))
        U = np.eye(self.dim, dtype=complex)
        for k in targets:
            U = embed(R, k, self.n) @ U
        self.apply_unitary(U)
        self.log.append(f"pulse {angle_deg:g}deg phase {phase_deg:g} on {targets}")

    def x(self, spins: Spins, angle_deg: float = 180.0) -> None:
        self.pulse(spins, angle_deg, 0.0)

    def y(self, spins: Spins, angle_deg: float = 180.0) -> None:
        self.pulse(spins, angle_deg, 90.0)

    def rz(self, spins: Spins, angle_deg: float) -> None:
        """Z rotation built from x and y pulses: Rx(-90), Ry(theta), Rx(+90)."""
        for k in _as_list(spins):
            self.pulse(k, 90.0, 180.0)
            self.pulse(k, angle_deg, 90.0)
            self.pulse(k, 90.0, 0.0)

    def hadamard(self, spins: Spins) -> None:
        """Hadamard (up to a global phase): Ry(90) then Rx(180)."""
        for k in _as_list(spins):
            self.pulse(k, 90.0, 90.0)
            self.pulse(k, 180.0, 0.0)

    # -------------------------------------------------------- free evolution

    def _propagator(self, t: float) -> np.ndarray:
        key = round(float(t), 15)
        P = self._prop_cache.get(key)
        if P is None:
            P = expm(self._L.toarray() * t)
            self._prop_cache[key] = P
        return P

    def delay(self, t: float) -> None:
        """Free evolution for ``t`` seconds (offsets, couplings, relaxation)."""
        if t < 0:
            raise ValueError("delay must be non-negative")
        if t == 0:
            return
        v = vec(self.rho)
        if self.dim**2 <= _DENSE_LIMIT:
            v = self._propagator(t) @ v
        else:
            v = expm_multiply(self._L * t, v)
        self.rho = unvec(v, self.dim)
        self.time += t
        self.log.append(f"delay {t * 1e3:.4g} ms")

    # ------------------------------------------------------ two-qubit gates

    def zz(
        self, a: int, b: int, phi_rad: float, n_intervals: Optional[int] = None
    ) -> None:
        """Apply ``exp(-i phi Z_a Z_b)`` using the J coupling between a and b.

        The free-evolution time is ``2 phi / (pi J_ab)``.  It is split into
        ``n_intervals`` equal delays separated by 180-degree x pulses that
        follow Walsh sign patterns: spins ``a`` and ``b`` share one pattern and
        every other spin gets its own.  Over the whole sequence every offset
        and every coupling except ``J_ab`` averages exactly to zero.
        """
        if a == b:
            raise ValueError("zz needs two different spins")
        J = self.system.coupling(a, b)
        if J == 0:
            raise ValueError(f"spins {a} and {b} are not coupled")
        total = 2.0 * phi_rad / (np.pi * J)
        if total < 0:
            raise ValueError("phi and J must have the same sign")
        others = [k for k in range(self.n) if k not in (a, b)]
        needed = len(others) + 2  # index 0 is unused (constant row)
        m = 2
        while m < needed:
            m *= 2
        if n_intervals is not None:
            if n_intervals < m:
                raise ValueError(f"need at least {m} intervals for {self.n} spins")
            m = n_intervals
        signs = {a: walsh_signs(m, 1), b: walsh_signs(m, 1)}
        for i, k in enumerate(others):
            signs[k] = walsh_signs(m, i + 2)
        tau = total / m
        current = {k: 1 for k in range(self.n)}
        for step in range(m):
            flips = [k for k in range(self.n) if signs[k][step] != current[k]]
            if flips:
                self.pulse(flips, 180.0, 0.0)
                for k in flips:
                    current[k] = -current[k]
            self.delay(tau)
        back = [k for k in range(self.n) if current[k] != 1]
        if back:
            self.pulse(back, 180.0, 0.0)

    def cz(self, a: int, b: int) -> None:
        """Controlled-Z (up to a global phase) from J evolution and z turns."""
        self.zz(a, b, np.pi / 4.0)
        self.rz(a, -90.0)
        self.rz(b, -90.0)

    def cnot(self, control: int, target: int) -> None:
        """CNOT = H(target) CZ H(target)."""
        self.hadamard(target)
        self.cz(control, target)
        self.hadamard(target)

    # -------------------------------------------------------------- readout

    def default_dwell(self) -> float:
        """Dwell time that puts every line well inside the spectral window."""
        fmax = 0.0
        for k in range(self.n):
            for _, f in self.system.line_frequencies(k):
                fmax = max(fmax, abs(f))
        fmax = max(fmax, 1.0)
        return 1.0 / (2.5 * fmax)

    def fid(
        self,
        detect: Optional[Spins] = None,
        n_points: int = 2048,
        dwell: Optional[float] = None,
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Free induction decay of the current state (state is not changed).

        The detected signal is ``s(t) = sum_k Tr(rho(t) |0><1|_k)`` over the
        spins in ``detect`` (all spins by default), which puts a spin with
        offset ``nu`` at ``+nu`` Hz.
        """
        spins = list(range(self.n)) if detect is None else _as_list(detect)
        dwell = self.default_dwell() if dwell is None else float(dwell)
        D = sum(embed(SIGMA_UP, k, self.n) for k in spins)
        # Tr(D rho) = vec(D^T) . vec(rho)
        dvec = vec(np.asarray(D).T)
        t = np.arange(n_points) * dwell
        traj = expm_multiply(
            sp.csc_matrix(self._L),
            vec(self.rho),
            start=0.0,
            stop=n_points * dwell,
            num=n_points,
            endpoint=False,
        )
        s = traj @ dvec
        return t, np.asarray(s)

    @staticmethod
    def spectrum(
        t: np.ndarray,
        s: np.ndarray,
        zero_fill: int = 2,
        line_broadening_hz: float = 0.0,
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Real (absorption) spectrum of an FID, frequency axis in Hz."""
        if len(t) < 2:
            raise ValueError("need at least two FID points")
        dwell = float(t[1] - t[0])
        y = np.asarray(s, dtype=complex) * np.exp(-np.pi * line_broadening_hz * t)
        y = y.copy()
        y[0] *= 0.5  # first-point correction removes the baseline offset
        n = len(y) * max(int(zero_fill), 1)
        S = np.fft.fftshift(np.fft.fft(y, n))
        f = np.fft.fftshift(np.fft.fftfreq(n, dwell))
        return f, np.real(S)

    def fit_lines(self, spin: int, t: np.ndarray, s: np.ndarray) -> List[Line]:
        """Least-squares amplitudes of the expected lines of ``spin``.

        Lines at the same frequency are merged.  Amplitudes are scaled so a
        fully polarised spin gives +1 (in ``|0>``) or -1 (in ``|1>``) in total.
        """
        rate = self.system.coherence_decay_rate(spin)
        groups: List[Tuple[List[str], float]] = []
        for bits, f in self.system.line_frequencies(spin):
            for g in groups:
                if abs(g[1] - f) < 1e-9:
                    g[0].append(bits)
                    break
            else:
                groups.append(([bits], f))
        A = np.stack([np.exp((2j * np.pi * f - rate) * t) for _, f in groups], axis=1)
        coef, *_ = np.linalg.lstsq(A, s, rcond=None)
        return [
            Line("|".join(g[0]), g[1], float(2.0 * np.real(c)))
            for g, c in zip(groups, coef)
        ]

    def readout(
        self,
        spin: int,
        n_points: int = 2048,
        dwell: Optional[float] = None,
        zero_fill: int = 2,
        line_broadening_hz: float = 2.0,
    ) -> Readout:
        """Read qubit ``spin``: 90-degree y pulse on it, then acquire its signal.

        The pulse turns ``|0>`` into a positive line and ``|1>`` into a negative
        one.  Each line of the multiplet belongs to one state of the partner
        spins.  The simulator's own state is not changed.
        """
        probe = self.copy()
        probe.pulse(spin, 90.0, 90.0)
        t, s = probe.fid(detect=spin, n_points=n_points, dwell=dwell)
        f, S = self.spectrum(
            t, s, zero_fill=zero_fill, line_broadening_hz=line_broadening_hz
        )
        lines = probe.fit_lines(spin, t, s)
        return Readout(spin, t, s, f, S, lines)

    def readout_all(self, n_points: int = 2048) -> List[Readout]:
        return [self.readout(k, n_points=n_points) for k in range(self.n)]
