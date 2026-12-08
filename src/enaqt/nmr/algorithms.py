"""Two-qubit algorithms, run at the pulse level as in the 1998 NMR experiments.

* Deutsch-Jozsa with one input qubit (Deutsch's problem): one oracle call
  tells a constant function from a balanced one.
* Grover search over four items: one iteration finds the marked item.

Both read their answer the NMR way, from the sign of the spectral lines
after a 90-degree readout pulse, and also report the exact populations.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional

import numpy as np

from .simulator import NMRSimulator, Readout
from .spins import SpinSystem

DEUTSCH_ORACLES: Dict[str, str] = {
    "constant_0": "constant",
    "constant_1": "constant",
    "balanced_id": "balanced",
    "balanced_not": "balanced",
}

GROVER_ITEMS = ("00", "01", "10", "11")


@dataclass
class DeutschResult:
    oracle: str
    expected: str
    answer: str
    p_correct: float
    populations: np.ndarray
    readout: Readout
    duration_s: float

    @property
    def correct(self) -> bool:
        return self.answer == self.expected


@dataclass
class GroverResult:
    marked: str
    found: str
    p_marked: float
    populations: np.ndarray
    readouts: List[Readout]
    duration_s: float

    @property
    def correct(self) -> bool:
        return self.found == self.marked


def _apply_deutsch_oracle(sim: NMRSimulator, oracle: str) -> None:
    """U_f |x>|y> = |x>|y xor f(x)> with qubit 0 = x, qubit 1 = y."""
    if oracle == "constant_0":
        return
    if oracle == "constant_1":
        sim.x(1)
    elif oracle == "balanced_id":
        sim.cnot(0, 1)
    elif oracle == "balanced_not":
        sim.cnot(0, 1)
        sim.x(1)
    else:
        raise ValueError(
            f"unknown oracle {oracle!r}; choose from {sorted(DEUTSCH_ORACLES)}"
        )


def run_deutsch(
    oracle: str,
    system: Optional[SpinSystem] = None,
    pulse_error: float = 0.0,
    n_points: int = 2048,
) -> DeutschResult:
    """Deutsch's algorithm on a two-spin molecule.

    Circuit: |0>|1> -> H H -> U_f -> H H.  Qubit 0 ends in ``|0>`` for a
    constant function and ``|1>`` for a balanced one, which shows up as a
    positive or a negative line in its spectrum.
    """
    if oracle not in DEUTSCH_ORACLES:
        raise ValueError(
            f"unknown oracle {oracle!r}; choose from {sorted(DEUTSCH_ORACLES)}"
        )
    system = SpinSystem.chloroform() if system is None else system
    if system.n_spins != 2:
        raise ValueError("Deutsch's algorithm here needs a two-spin system")
    sim = NMRSimulator(system, pulse_error=pulse_error)
    sim.x(1)
    sim.hadamard([0, 1])
    _apply_deutsch_oracle(sim, oracle)
    sim.hadamard([0, 1])
    pops = sim.populations()
    p0 = float(pops[0] + pops[1])  # qubit 0 in |0>
    expected = DEUTSCH_ORACLES[oracle]
    ro = sim.readout(0, n_points=n_points)
    answer = "constant" if ro.bit == "0" else "balanced"
    p_correct = p0 if expected == "constant" else 1.0 - p0
    return DeutschResult(oracle, expected, answer, p_correct, pops, ro, sim.time)


def _phase_flip(sim: NMRSimulator, item: str) -> None:
    """Flip the sign of basis state ``|item>`` with X conjugation around CZ."""
    zeros = [k for k, b in enumerate(item) if b == "0"]
    if zeros:
        sim.x(zeros)
    sim.cz(0, 1)
    if zeros:
        sim.x(zeros)


def grover_circuit(sim: NMRSimulator, marked: str) -> None:
    """One Grover iteration on two qubits, starting from ``|00>``."""
    if marked not in GROVER_ITEMS:
        raise ValueError(f"marked must be one of {GROVER_ITEMS}")
    sim.hadamard([0, 1])
    _phase_flip(sim, marked)  # oracle
    sim.hadamard([0, 1])  # diffusion: H (phase flip of |00>) H
    _phase_flip(sim, "00")
    sim.hadamard([0, 1])


def run_grover(
    marked: str,
    system: Optional[SpinSystem] = None,
    pulse_error: float = 0.0,
    n_points: int = 2048,
    with_readout: bool = True,
) -> GroverResult:
    """Grover search for ``marked`` among the four states of two qubits."""
    system = SpinSystem.chloroform() if system is None else system
    if system.n_spins != 2:
        raise ValueError("Grover search here needs a two-spin system")
    sim = NMRSimulator(system, pulse_error=pulse_error)
    grover_circuit(sim, marked)
    pops = sim.populations()
    readouts: List[Readout] = []
    if with_readout:
        readouts = sim.readout_all(n_points=n_points)
        found = "".join(r.bit for r in readouts)
    else:
        found = GROVER_ITEMS[int(np.argmax(pops))]
    return GroverResult(
        marked, found, sim.probability(marked), pops, readouts, sim.time
    )


def grover_success_vs_dephasing(
    rates_over_coupling: np.ndarray,
    marked: str = "11",
    system: Optional[SpinSystem] = None,
) -> np.ndarray:
    """Probability of finding ``marked`` as extra dephasing grows.

    ``rates_over_coupling`` are extra pure-dephasing rates (1/s) divided by
    the angular strength ``2 pi J`` of the coupling that drives the two-qubit
    gates, the same "noise over coupling" scale as the transport sweep.
    """
    base = SpinSystem.chloroform() if system is None else system
    coupling = 2.0 * np.pi * base.coupling(0, 1)
    out = np.empty(len(rates_over_coupling))
    for i, x in enumerate(rates_over_coupling):
        sysx = base.with_extra_dephasing(float(x) * coupling)
        res = run_grover(marked, system=sysx, with_readout=False)
        out[i] = res.p_marked
    return out
