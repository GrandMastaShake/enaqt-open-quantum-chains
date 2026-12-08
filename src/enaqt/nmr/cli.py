"""Command line for the NMR simulator: ``python -m enaqt.nmr <command>``.

Commands:

* ``spectrum`` - spectrum of an N-spin molecule after a 90-degree pulse.
* ``deutsch``  - Deutsch-Jozsa on all four oracles, read from the spectrum.
* ``grover``   - Grover search for each of the four items.
* ``sweep``    - the same dephasing sweep on transport and on Grover.
* ``all``      - everything above.

All output is plain ASCII.  Figures and a JSON summary go to ``--out``.
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

import numpy as np

from .algorithms import (
    DEUTSCH_ORACLES,
    GROVER_ITEMS,
    grover_success_vs_dephasing,
    run_deutsch,
    run_grover,
)
from .simulator import NMRSimulator, Readout
from .spins import SpinSystem
from .transport import transport_sweep


def _plt() -> Any:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    return plt


def _system(n_spins: int) -> SpinSystem:
    return SpinSystem.chloroform() if n_spins == 2 else SpinSystem.chain(n_spins)


def _lines_text(ro: Readout) -> List[str]:
    out = []
    for line in ro.lines:
        partner = line.partner_bits or "-"
        out.append(
            f"    line {line.frequency_hz:9.1f} Hz  partners {partner:>5}  "
            f"amplitude {line.amplitude:+.3f}"
        )
    return out


def _plot_readout(ax: Any, ro: Readout, title: str) -> None:
    ax.plot(ro.freqs, ro.spectrum, lw=1.0)
    ax.axhline(0.0, color="0.6", lw=0.5)
    freqs = [line.frequency_hz for line in ro.lines]
    for fr in freqs:
        ax.axvline(fr, color="0.85", lw=0.5, zorder=0)
    pad = max(60.0, 0.5 * (max(freqs) - min(freqs)))
    ax.set_xlim(min(freqs) - pad, max(freqs) + pad)
    ax.set_title(title, fontsize=9)
    ax.set_xlabel("frequency (Hz)")
    ax.invert_xaxis()  # NMR convention: frequency grows to the left


# ---------------------------------------------------------------- commands


def cmd_spectrum(n_spins: int, out: Optional[Path]) -> Dict[str, Any]:
    system = _system(n_spins)
    sim = NMRSimulator(system)
    sim.y(range(n_spins), 90.0)
    t, s = sim.fid()
    f, S = sim.spectrum(t, s, line_broadening_hz=2.0)
    print(f"Spectrum of {n_spins} spins after a 90-degree y pulse on all of them")
    print(f"  offsets (Hz): {', '.join(f'{v:g}' for v in system.offsets_hz)}")
    for (a, b), J in system.couplings_hz.items():
        print(f"  J({a},{b}) = {J:g} Hz")
    lines: Dict[str, List[float]] = {}
    for k in range(n_spins):
        freqs = sorted(
            {round(fr, 6) for _, fr in system.line_frequencies(k)}, reverse=True
        )
        lines[str(k)] = freqs
        print(
            f"  spin {k} ({system.names[k]}): {len(freqs)} distinct lines at "
            + ", ".join(f"{fr:.1f}" for fr in freqs)
            + " Hz"
        )
    if out is not None:
        plt = _plt()
        fig, ax = plt.subplots(figsize=(8, 3))
        ax.plot(f, S, lw=1.0)
        ax.set_xlabel("frequency (Hz)")
        ax.set_ylabel("signal (a.u.)")
        ax.set_title(f"{n_spins}-spin NMR spectrum (J-split multiplets)")
        ax.invert_xaxis()
        fig.tight_layout()
        fig.savefig(out / f"nmr_spectrum_{n_spins}spins.png", dpi=150)
        plt.close(fig)
    return {"n_spins": n_spins, "line_frequencies_hz": lines}


def cmd_deutsch(out: Optional[Path], pulse_error: float = 0.0) -> Dict[str, Any]:
    print("Deutsch-Jozsa (1 input qubit + 1 ancilla) on 13C-chloroform, J = 215 Hz")
    results = []
    for oracle in DEUTSCH_ORACLES:
        r = run_deutsch(oracle, pulse_error=pulse_error)
        flag = "OK " if r.correct else "BAD"
        print(
            f"  [{flag}] oracle {oracle:<13} spectrum says {r.answer:<9} "
            f"(true: {r.expected}), P(correct) = {r.p_correct:.4f}"
        )
        for txt in _lines_text(r.readout):
            print(txt)
        results.append(r)
    if out is not None:
        plt = _plt()
        fig, axes = plt.subplots(2, 2, figsize=(9, 5.5))
        for ax, r in zip(axes.ravel(), results):
            _plot_readout(ax, r.readout, f"{r.oracle}: {r.answer}")
        fig.suptitle(
            "Deutsch-Jozsa readout of qubit 0 (13C): up = constant, down = balanced"
        )
        fig.tight_layout()
        fig.savefig(out / "nmr_deutsch_spectra.png", dpi=150)
        plt.close(fig)
    return {
        r.oracle: {"answer": r.answer, "expected": r.expected, "p_correct": r.p_correct}
        for r in results
    }


def cmd_grover(out: Optional[Path], pulse_error: float = 0.0) -> Dict[str, Any]:
    print("Grover search over 4 items, one iteration, 13C-chloroform")
    results = []
    for item in GROVER_ITEMS:
        r = run_grover(item, pulse_error=pulse_error)
        flag = "OK " if r.correct else "BAD"
        pops = " ".join(f"{p:.3f}" for p in r.populations)
        print(
            f"  [{flag}] marked {item}: spectra read {r.found}, "
            f"P(marked) = {r.p_marked:.4f}, populations [{pops}]"
        )
        results.append(r)
    if out is not None:
        plt = _plt()
        fig, axes = plt.subplots(4, 2, figsize=(9, 9))
        for row, r in zip(axes, results):
            for ax, ro in zip(row, r.readouts):
                name = SpinSystem.chloroform().names[ro.spin]
                _plot_readout(
                    ax, ro, f"marked {r.marked}: qubit {ro.spin} ({name}) = {ro.bit}"
                )
        fig.suptitle("Grover readout: one spectrum per qubit, line sign gives the bit")
        fig.tight_layout()
        fig.savefig(out / "nmr_grover_spectra.png", dpi=150)
        plt.close(fig)
    return {r.marked: {"found": r.found, "p_marked": r.p_marked} for r in results}


def cmd_sweep(
    out: Optional[Path], n_points: int = 23, n_sites: int = 4
) -> Dict[str, Any]:
    bias = 5.0
    x = np.logspace(-3, 2.5, n_points)
    print("Same noise, two jobs: dephasing rate / coupling from 1e-3 to 3e2")
    print(
        f"  transport: {n_sites}-spin funnel, total bias {bias:g}, kappa 0.1, Gamma 0.01"
    )
    _, eta = transport_sweep(n_sites, bias, x)
    p = grover_success_vs_dephasing(x)
    i_best = int(np.argmax(eta))
    print("   noise/coupling   transport yield   Grover P(found)")
    for xi, e, pi in zip(x, eta, p):
        mark = "  <- best transport" if xi == x[i_best] else ""
        print(f"   {xi:12.4g}   {e:15.4f}   {pi:15.4f}{mark}")
    rule = bias / (n_sites - 1)
    print(
        f"  Transport peaks at noise ~ {x[i_best]:.3g} x coupling (paper's mismatch rule: "
        f"{rule:.3g}); computing only gets worse as noise grows."
    )
    if out is not None:
        plt = _plt()
        fig, ax = plt.subplots(figsize=(7, 4))
        ax.semilogx(x, eta, "o-", label=f"transport yield ({n_sites}-spin funnel)")
        ax.semilogx(x, p, "s-", label="Grover success (2 qubits)")
        ax.axvline(rule, color="0.6", ls="--", lw=1, label="mismatch rule bias/(N-1)")
        ax.axhline(0.25, color="0.8", ls=":", lw=1, label="random guess (1/4)")
        ax.set_xlabel("dephasing rate / coupling")
        ax.set_ylabel("probability")
        ax.set_ylim(0, 1.02)
        ax.set_title("Noise helps transport, hurts computing")
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(out / "nmr_noise_sweep.png", dpi=150)
        plt.close(fig)
    return {
        "noise_over_coupling": x.tolist(),
        "transport_yield": eta.tolist(),
        "grover_success": p.tolist(),
        "best_noise_transport": float(x[i_best]),
        "mismatch_rule": rule,
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="python -m enaqt.nmr",
        description="Simulate a small NMR quantum computer, noise included.",
    )
    parser.add_argument(
        "command",
        choices=["spectrum", "deutsch", "grover", "sweep", "all"],
        help="what to run",
    )
    parser.add_argument(
        "--out", default="nmr_output", help="folder for figures and JSON"
    )
    parser.add_argument("--no-plots", action="store_true", help="skip figures and JSON")
    parser.add_argument(
        "--spins", type=int, default=3, help="spins for 'spectrum' (1 to 5)"
    )
    parser.add_argument(
        "--pulse-error",
        type=float,
        default=0.0,
        help="fractional flip-angle error, e.g. 0.05",
    )
    parser.add_argument(
        "--points", type=int, default=23, help="points in the noise sweep"
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    if not 1 <= args.spins <= 5:
        print("error: --spins must be between 1 and 5")
        return 2
    out: Optional[Path] = None
    if not args.no_plots:
        out = Path(args.out)
        out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    summary: Dict[str, Any] = {}
    if args.command in ("spectrum", "all"):
        summary["spectrum"] = cmd_spectrum(args.spins, out)
        print()
    if args.command in ("deutsch", "all"):
        summary["deutsch"] = cmd_deutsch(out, args.pulse_error)
        print()
    if args.command in ("grover", "all"):
        summary["grover"] = cmd_grover(out, args.pulse_error)
        print()
    if args.command in ("sweep", "all"):
        summary["sweep"] = cmd_sweep(out, args.points)
        print()
    if out is not None:
        with open(out / f"nmr_{args.command}.json", "w", encoding="ascii") as fh:
            json.dump(summary, fh, indent=2)
        print(f"Figures and JSON written to {out.resolve()}")
    print(f"Done in {time.time() - t0:.1f} s")
    return 0
