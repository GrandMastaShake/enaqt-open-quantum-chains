"""Spin operators and the model of a small NMR spin system.

Conventions (used by every module in ``enaqt.nmr``):

* Qubit ``k`` is nuclear spin ``k``.  ``|0>`` is spin up (along the field),
  ``|1>`` is spin down.  Qubit 0 is the leftmost factor of every tensor
  product, so basis state ``|q0 q1 ...>`` has index ``int("q0q1...", 2)``.
* Frequencies are in Hz, times in seconds, rates in 1/s.
* The Hamiltonian is written in the rotating frame of the spectrometer,
  in the weak-coupling limit::

      H / (2 pi) = sum_k nu_k Iz_k + sum_{k<l} J_kl Iz_k Iz_l

  with ``Iz = Z / 2``.
* Relaxation per spin: ``T1`` is amplitude damping towards ``|0>`` and the
  rest of ``1/T2`` is pure dephasing, so a single-spin coherence decays at
  exactly ``1/T2``.  ``extra_dephasing`` adds a pure-dephasing rate (1/s) to
  every spin on top of that; it is the knob for noise sweeps.
* Density matrices are vectorised by stacking columns, as in
  :mod:`enaqt.core`, so ``vec(A X B) = (B^T kron A) vec(X)``.
"""

from __future__ import annotations

from typing import Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
import scipy.sparse as sp

I2 = np.eye(2, dtype=complex)
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)
#: |0><1|: removes a quantum of spin-down excitation.  Detecting this
#: operator gives a line at ``+nu`` for a spin with offset ``nu``.
SIGMA_UP = np.array([[0, 1], [0, 0]], dtype=complex)
#: |1><0|
SIGMA_DOWN = np.array([[0, 0], [1, 0]], dtype=complex)
#: |1><1|: "excited" projector, used by the transport model.
NUM = np.array([[0, 0], [0, 1]], dtype=complex)

FloatOrSeq = Union[float, Sequence[float]]


def embed(op: np.ndarray, k: int, n: int) -> np.ndarray:
    """Place a single-spin operator on spin ``k`` of an ``n``-spin register."""
    if not 0 <= k < n:
        raise ValueError(f"spin index {k} out of range for {n} spins")
    out = np.array([[1.0 + 0j]])
    for j in range(n):
        out = np.kron(out, op if j == k else I2)
    return out


def rotation(angle_rad: float, phase_rad: float) -> np.ndarray:
    """Single-spin rotation by ``angle`` about an axis in the xy-plane.

    The axis is ``cos(phase) x + sin(phase) y``, so phase 0 is a pulse about
    x and phase pi/2 a pulse about y.  ``R = exp(-i angle n.sigma / 2)``.
    """
    axis = np.cos(phase_rad) * SX + np.sin(phase_rad) * SY
    half = angle_rad / 2.0
    return np.cos(half) * I2 - 1j * np.sin(half) * axis


def rz_matrix(angle_rad: float) -> np.ndarray:
    """``exp(-i angle Z / 2)``."""
    half = angle_rad / 2.0
    return np.array([[np.exp(-1j * half), 0], [0, np.exp(1j * half)]], dtype=complex)


def lindbladian(H: np.ndarray, c_ops: Sequence[np.ndarray]) -> sp.csr_matrix:
    """Column-stacked Lindblad superoperator as a sparse matrix.

    ``d vec(rho)/dt = L vec(rho)`` with
    ``L = -i(I kron H - H^T kron I) + sum_c [conj(c) kron c
    - 1/2 I kron c^dag c - 1/2 (c^dag c)^T kron I]``.
    """
    d = H.shape[0]
    eye = sp.identity(d, dtype=complex, format="csr")
    Hs = sp.csr_matrix(H)
    L = -1j * (sp.kron(eye, Hs) - sp.kron(Hs.T, eye))
    for c in c_ops:
        cs = sp.csr_matrix(c)
        cdc = (cs.conj().T @ cs).tocsr()
        L = (
            L
            + sp.kron(cs.conj(), cs)
            - 0.5 * sp.kron(eye, cdc)
            - 0.5 * sp.kron(cdc.T, eye)
        )
    return sp.csr_matrix(L)


def vec(rho: np.ndarray) -> np.ndarray:
    """Column-stack a matrix."""
    return np.asarray(rho).reshape(-1, order="F")


def unvec(v: np.ndarray, d: int) -> np.ndarray:
    """Inverse of :func:`vec`."""
    return np.asarray(v).reshape((d, d), order="F")


def _per_spin(value: FloatOrSeq, n: int, name: str) -> Tuple[float, ...]:
    if isinstance(value, (int, float)):
        return tuple(float(value) for _ in range(n))
    vals = tuple(float(v) for v in value)
    if len(vals) != n:
        raise ValueError(f"{name} needs {n} values, got {len(vals)}")
    return vals


class SpinSystem:
    """A molecule's worth of nuclear spins: offsets, J couplings, relaxation.

    Args:
        offsets_hz: Rotating-frame offset of each spin (Hz).
        couplings_hz: Scalar J couplings in Hz, keyed by spin pairs ``(k, l)``.
        t1_s: T1 per spin (s), or one value for all.  ``inf`` means none.
        t2_s: T2 per spin (s), or one value for all.  Must satisfy
            ``T2 <= 2 T1``.
        extra_dephasing: Extra pure-dephasing rate (1/s) on every spin.
        names: Optional labels, for example ``("13C", "1H")``.
    """

    def __init__(
        self,
        offsets_hz: Sequence[float],
        couplings_hz: Optional[Dict[Tuple[int, int], float]] = None,
        t1_s: FloatOrSeq = float("inf"),
        t2_s: FloatOrSeq = float("inf"),
        extra_dephasing: float = 0.0,
        names: Optional[Sequence[str]] = None,
    ) -> None:
        self.offsets_hz: Tuple[float, ...] = tuple(float(v) for v in offsets_hz)
        n = len(self.offsets_hz)
        if n < 1:
            raise ValueError("need at least one spin")
        self.couplings_hz: Dict[Tuple[int, int], float] = {}
        for (a, b), J in (couplings_hz or {}).items():
            if a == b or not (0 <= a < n and 0 <= b < n):
                raise ValueError(f"bad coupling pair {(a, b)} for {n} spins")
            self.couplings_hz[(min(a, b), max(a, b))] = float(J)
        self.t1_s: Tuple[float, ...] = _per_spin(t1_s, n, "t1_s")
        self.t2_s: Tuple[float, ...] = _per_spin(t2_s, n, "t2_s")
        for k, (t1, t2) in enumerate(zip(self.t1_s, self.t2_s)):
            if t1 <= 0 or t2 <= 0:
                raise ValueError("T1 and T2 must be positive")
            if t2 > 2 * t1 * (1 + 1e-12):
                raise ValueError(f"spin {k}: T2 = {t2} s exceeds 2 T1 = {2 * t1} s")
        if extra_dephasing < 0:
            raise ValueError("extra_dephasing must be >= 0")
        self.extra_dephasing = float(extra_dephasing)
        if names is None:
            self.names: Tuple[str, ...] = tuple(f"S{k}" for k in range(n))
        elif len(names) != n:
            raise ValueError("names must have one entry per spin")
        else:
            self.names = tuple(str(v) for v in names)

    # ------------------------------------------------------------------ basics

    @property
    def n_spins(self) -> int:
        return len(self.offsets_hz)

    @property
    def dim(self) -> int:
        return 2**self.n_spins

    def coupling(self, a: int, b: int) -> float:
        """J between spins ``a`` and ``b`` in Hz (0 if not coupled)."""
        return self.couplings_hz.get((min(a, b), max(a, b)), 0.0)

    def with_extra_dephasing(self, rate: float) -> "SpinSystem":
        """Copy of this system with a different ``extra_dephasing``."""
        return SpinSystem(
            offsets_hz=self.offsets_hz,
            couplings_hz=dict(self.couplings_hz),
            t1_s=self.t1_s,
            t2_s=self.t2_s,
            extra_dephasing=rate,
            names=self.names,
        )

    def coherence_decay_rate(self, k: int) -> float:
        """Total decay rate (1/s) of a single-quantum coherence of spin ``k``."""
        return 1.0 / self.t2_s[k] + self.extra_dephasing

    # ------------------------------------------------------- physics objects

    def hamiltonian(self) -> np.ndarray:
        """Rotating-frame Hamiltonian in rad/s (diagonal in the z basis)."""
        n = self.n_spins
        diag = np.zeros(self.dim)
        for idx in range(self.dim):
            m = [0.5 if ((idx >> (n - 1 - k)) & 1) == 0 else -0.5 for k in range(n)]
            e = sum(self.offsets_hz[k] * m[k] for k in range(n))
            for (a, b), J in self.couplings_hz.items():
                e += J * m[a] * m[b]
            diag[idx] = 2.0 * np.pi * e
        return np.diag(diag).astype(complex)

    def collapse_operators(self) -> List[np.ndarray]:
        """Lindblad operators for T1, T2 and ``extra_dephasing``."""
        n = self.n_spins
        ops: List[np.ndarray] = []
        for k in range(n):
            t1 = self.t1_s[k]
            t2 = self.t2_s[k]
            r1 = 0.0 if np.isinf(t1) else 1.0 / t1
            r_phi = max(1.0 / t2 - 0.5 * r1, 0.0) + self.extra_dephasing
            if r1 > 0:
                ops.append(np.sqrt(r1) * embed(SIGMA_UP, k, n))
            if r_phi > 0:
                # D[sqrt(r/2) Z] damps the coherence at rate r.
                ops.append(np.sqrt(r_phi / 2.0) * embed(SZ, k, n))
        return ops

    def liouvillian(self) -> sp.csr_matrix:
        return lindbladian(self.hamiltonian(), self.collapse_operators())

    def line_frequencies(self, k: int) -> List[Tuple[str, float]]:
        """Expected lines of spin ``k``: ``(partner_bits, frequency_hz)``.

        ``partner_bits`` lists the states of the other spins in order, so for
        three spins and ``k = 1`` the label ``"01"`` means spin 0 in ``|0>``
        and spin 2 in ``|1>``.  A partner in ``|0>`` shifts the line by
        ``+J/2``, a partner in ``|1>`` by ``-J/2``.
        """
        others = [j for j in range(self.n_spins) if j != k]
        lines: List[Tuple[str, float]] = []
        for cfg in range(2 ** len(others)):
            bits = format(cfg, f"0{len(others)}b") if others else ""
            f = self.offsets_hz[k]
            for j, bit in zip(others, bits):
                f += self.coupling(k, j) * (0.5 if bit == "0" else -0.5)
            lines.append((bits, f))
        return lines

    # ---------------------------------------------------------------- presets

    @classmethod
    def chloroform(cls) -> "SpinSystem":
        """Two-qubit 13C-labelled chloroform, the classic NMR test molecule.

        J(C-H) of about 215 Hz, as used in the 1998 Chuang, Gershenfeld and
        Kubinec Grover experiment.  Offsets and relaxation times are
        illustrative values of the right order, not measurements.
        """
        return cls(
            offsets_hz=(400.0, -300.0),
            couplings_hz={(0, 1): 215.0},
            t1_s=(15.0, 7.0),
            t2_s=(0.4, 2.0),
            names=("13C", "1H"),
        )

    @classmethod
    def chain(
        cls,
        n: int,
        j_hz: float = 50.0,
        spacing_hz: float = 300.0,
        t1_s: float = 5.0,
        t2_s: float = 1.0,
    ) -> "SpinSystem":
        """``n`` spins in a line with nearest-neighbour coupling ``j_hz``.

        Offsets are spread by ``spacing_hz`` and centred on zero.  Neighbour
        couplings get a small step (``j_hz``, ``1.3 j_hz``, ...) so that no two
        lines of the same spin coincide.
        """
        if n < 1:
            raise ValueError("n must be >= 1")
        offsets = [spacing_hz * (k - (n - 1) / 2.0) for k in range(n)]
        couplings = {(k, k + 1): j_hz * (1.0 + 0.3 * k) for k in range(n - 1)}
        return cls(offsets_hz=offsets, couplings_hz=couplings, t1_s=t1_s, t2_s=t2_s)
