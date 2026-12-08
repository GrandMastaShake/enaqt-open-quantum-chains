"""A small NMR quantum computer simulator, noise included.

Nuclear spins in a molecule are the qubits, RF pulses are the single-qubit
gates, J-coupling delays are the two-qubit gates, and the readout is the
spectrum.  See ``NMR_SIMULATOR.md`` at the repository root.

Quick use::

    from enaqt.nmr import SpinSystem, NMRSimulator, run_grover

    result = run_grover("10")
    print(result.found, result.p_marked)
"""

from .algorithms import (
    DEUTSCH_ORACLES,
    GROVER_ITEMS,
    grover_success_vs_dephasing,
    run_deutsch,
    run_grover,
)
from .simulator import Line, NMRSimulator, Readout
from .spins import SpinSystem
from .transport import funnel_energies, spin_chain_yield, transport_sweep

__all__ = [
    "DEUTSCH_ORACLES",
    "GROVER_ITEMS",
    "Line",
    "NMRSimulator",
    "Readout",
    "SpinSystem",
    "funnel_energies",
    "grover_success_vs_dephasing",
    "run_deutsch",
    "run_grover",
    "spin_chain_yield",
    "transport_sweep",
]
