"""Tests for the NMR quantum computer simulator (``enaqt.nmr``)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose

from enaqt.core import analytical_yield, hamiltonian_funnel, liouvillian
from enaqt.nmr import (
    DEUTSCH_ORACLES,
    GROVER_ITEMS,
    NMRSimulator,
    SpinSystem,
    funnel_energies,
    grover_success_vs_dephasing,
    run_deutsch,
    run_grover,
    spin_chain_yield,
    transport_sweep,
)
from enaqt.nmr import cli as nmr_cli
from enaqt.nmr.simulator import Line, walsh_signs
from enaqt.nmr.spins import SX, SZ, embed, rotation, rz_matrix, unvec, vec

REPO = Path(__file__).resolve().parents[1]

H1 = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)
I1 = np.eye(2, dtype=complex)
CZ = np.diag([1, 1, 1, -1]).astype(complex)
CNOT = np.array([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]], dtype=complex)


def noiseless(system: SpinSystem) -> SpinSystem:
    return SpinSystem(system.offsets_hz, dict(system.couplings_hz), names=system.names)


def process(system: SpinSystem, ops) -> np.ndarray:
    """Superoperator of a pulse program, built column by column."""
    d = system.dim
    out = np.zeros((d * d, d * d), dtype=complex)
    sim = NMRSimulator(system)
    for i in range(d):
        for j in range(d):
            sim.rho = np.zeros((d, d), dtype=complex)
            sim.rho[i, j] = 1.0
            ops(sim)
            out[:, i + j * d] = vec(sim.rho)
    return out


def same_gate(S: np.ndarray, U: np.ndarray) -> bool:
    """Superoperators agree, so the unitaries agree up to a global phase."""
    return bool(np.allclose(S, np.kron(U.conj(), U), atol=1e-8))


# ------------------------------------------------------------------- spins


class TestSpins:
    def test_embed_and_rotation(self):
        Z0 = embed(SZ, 0, 2)
        assert_allclose(Z0, np.kron(SZ, I1))
        with pytest.raises(ValueError):
            embed(SZ, 2, 2)
        R = rotation(np.pi, 0.0)
        assert_allclose(R, -1j * SX, atol=1e-12)
        assert_allclose(rz_matrix(0.0), I1)

    def test_vec_roundtrip(self):
        A = np.arange(9).reshape(3, 3) + 0j
        assert_allclose(unvec(vec(A), 3), A)

    def test_validation(self):
        with pytest.raises(ValueError):
            SpinSystem([])
        with pytest.raises(ValueError):
            SpinSystem([0.0, 1.0], {(0, 0): 5.0})
        with pytest.raises(ValueError):
            SpinSystem([0.0], t1_s=1.0, t2_s=3.0)
        with pytest.raises(ValueError):
            SpinSystem([0.0], t1_s=-1.0)
        with pytest.raises(ValueError):
            SpinSystem([0.0, 1.0], t2_s=[1.0])
        with pytest.raises(ValueError):
            SpinSystem([0.0], extra_dephasing=-1.0)
        with pytest.raises(ValueError):
            SpinSystem([0.0], names=["a", "b"])
        with pytest.raises(ValueError):
            SpinSystem.chain(0)

    def test_coupling_keys_are_sorted(self):
        s = SpinSystem([0.0, 0.0], {(1, 0): 7.0})
        assert s.coupling(0, 1) == 7.0
        assert s.coupling(1, 0) == 7.0
        assert s.names == ("S0", "S1")

    def test_hamiltonian_energies(self):
        s = SpinSystem([100.0, -50.0], {(0, 1): 10.0})
        E = np.real(np.diag(s.hamiltonian())) / (2 * np.pi)
        # |00>: (100 - 50)/2 + 10/4
        assert_allclose(E[0], 25.0 + 2.5)
        assert_allclose(E[3], -25.0 + 2.5)

    def test_line_frequencies(self):
        s = SpinSystem.chloroform()
        lines = dict(s.line_frequencies(0))
        assert_allclose(lines["0"], 400.0 + 107.5)
        assert_allclose(lines["1"], 400.0 - 107.5)

    def test_extra_dephasing_copy(self):
        s = SpinSystem.chloroform().with_extra_dephasing(3.0)
        assert s.extra_dephasing == 3.0
        assert_allclose(s.coherence_decay_rate(1), 1 / 2.0 + 3.0)


# ------------------------------------------------------------------- gates


class TestGates:
    def test_walsh_signs(self):
        rows = [walsh_signs(8, k) for k in range(8)]
        assert np.all(rows[0] == 1)
        for a in range(1, 8):
            assert rows[a].sum() == 0
            for b in range(1, 8):
                if a != b:
                    assert (rows[a] * rows[b]).sum() == 0
        with pytest.raises(ValueError):
            walsh_signs(6, 1)
        with pytest.raises(ValueError):
            walsh_signs(4, 4)

    def test_single_qubit_gates(self):
        s = noiseless(SpinSystem.chloroform())
        assert same_gate(process(s, lambda m: m.hadamard(0)), np.kron(H1, I1))
        th = np.deg2rad(37.0)
        assert same_gate(
            process(s, lambda m: m.rz(1, 37.0)), np.kron(I1, rz_matrix(th))
        )
        assert same_gate(process(s, lambda m: m.x(0)), np.kron(SX, I1))

    def test_cz_and_cnot(self):
        s = noiseless(SpinSystem.chloroform())
        assert same_gate(process(s, lambda m: m.cz(0, 1)), CZ)
        assert same_gate(process(s, lambda m: m.cnot(0, 1)), CNOT)
        swap = CNOT.reshape(2, 2, 2, 2).transpose(1, 0, 3, 2).reshape(4, 4)
        assert same_gate(process(s, lambda m: m.cnot(1, 0)), swap)

    def test_cz_refocuses_other_couplings(self):
        # Every pair coupled: the Walsh pattern must cancel J_02 and J_12.
        s = SpinSystem([-210.0, 35.0, 260.0], {(0, 1): 48.0, (1, 2): 71.0, (0, 2): 9.0})
        assert same_gate(process(s, lambda m: m.cz(0, 1)), np.kron(CZ, I1))
        assert same_gate(process(s, lambda m: m.cz(1, 2)), np.kron(I1, CZ))
        cz02 = np.diag([1, 1, 1, 1, 1, -1, 1, -1]).astype(complex)
        assert same_gate(process(s, lambda m: m.cz(0, 2)), cz02)

    def test_zz_errors(self):
        sim = NMRSimulator(SpinSystem.chain(3))
        with pytest.raises(ValueError):
            sim.zz(0, 0, 0.1)
        with pytest.raises(ValueError):
            sim.zz(0, 2, 0.1)  # not coupled
        with pytest.raises(ValueError):
            sim.zz(0, 1, -0.1)
        with pytest.raises(ValueError):
            sim.zz(0, 1, 0.1, n_intervals=2)
        sim.zz(0, 1, 0.1, n_intervals=8)  # explicit longer pattern is fine

    def test_pulse_error_spoils_gate(self):
        s = noiseless(SpinSystem.chloroform())
        sim = NMRSimulator(s, pulse_error=0.1)
        sim.x(0)
        assert sim.probability("10") < 0.99


# -------------------------------------------------------------- relaxation


class TestRelaxation:
    def test_t1_recovery(self):
        s = SpinSystem([0.0], t1_s=2.0, t2_s=1.0)
        sim = NMRSimulator(s)
        sim.reset("1")
        sim.delay(1.5)
        assert_allclose(sim.probability("1"), np.exp(-1.5 / 2.0), rtol=1e-10)
        assert_allclose(sim.time, 1.5)

    def test_t2_decay_of_fid(self):
        s = SpinSystem([50.0], t1_s=10.0, t2_s=0.2)
        sim = NMRSimulator(s)
        sim.y(0, 90.0)
        t, sig = sim.fid(n_points=256, dwell=1e-3)
        assert_allclose(np.abs(sig), 0.5 * np.exp(-t / 0.2), rtol=1e-6, atol=1e-12)

    def test_extra_dephasing_speeds_decay(self):
        s = SpinSystem([50.0], t2_s=1.0, extra_dephasing=9.0)
        sim = NMRSimulator(s)
        sim.y(0, 90.0)
        t, sig = sim.fid(n_points=64, dwell=1e-3)
        assert_allclose(np.abs(sig), 0.5 * np.exp(-10.0 * t), rtol=1e-6)

    def test_delay_validation_and_zero(self):
        sim = NMRSimulator(SpinSystem([0.0]))
        sim.delay(0.0)
        with pytest.raises(ValueError):
            sim.delay(-1.0)

    def test_large_register_uses_sparse_path(self):
        s = SpinSystem.chain(5, t2_s=0.5)
        sim = NMRSimulator(s)
        sim.hadamard(2)
        sim.delay(1e-3)
        assert_allclose(np.trace(sim.rho).real, 1.0, atol=1e-10)
        assert sim.purity() < 1.0

    def test_trace_and_hermiticity_kept(self):
        sim = NMRSimulator(SpinSystem.chloroform())
        sim.hadamard([0, 1])
        sim.cz(0, 1)
        sim.delay(0.05)
        assert_allclose(np.trace(sim.rho).real, 1.0, atol=1e-10)
        assert_allclose(sim.rho, sim.rho.conj().T, atol=1e-12)


# ----------------------------------------------------------------- readout


class TestReadout:
    def test_line_at_plus_offset(self):
        s = SpinSystem([120.0], t2_s=0.5)
        sim = NMRSimulator(s)
        sim.y(0, 90.0)
        t, sig = sim.fid(n_points=1024)
        f, S = sim.spectrum(t, sig, line_broadening_hz=1.0)
        assert abs(f[np.argmax(S)] - 120.0) < 1.0
        with pytest.raises(ValueError):
            sim.spectrum(t[:1], sig[:1])

    @pytest.mark.parametrize("bits", ["00", "01", "10", "11"])
    def test_readout_reads_basis_states(self, bits):
        sim = NMRSimulator(SpinSystem.chloroform())
        sim.reset(bits)
        ro = sim.readout_all(n_points=1024)
        assert "".join(r.bit for r in ro) == bits
        for r in ro:
            # One line carries the signal: the one for the partner's state.
            big = [line for line in r.lines if abs(line.amplitude) > 0.5]
            assert len(big) == 1
            partner = bits[1 - r.spin]
            assert big[0].partner_bits == partner
            assert big[0].state == bits[r.spin]
            assert abs(r.polarization) > 0.9

    def test_reset_validation(self):
        sim = NMRSimulator(SpinSystem.chloroform())
        with pytest.raises(ValueError):
            sim.reset("0")
        with pytest.raises(ValueError):
            sim.reset("0a")

    def test_fidelity_and_copy(self):
        sim = NMRSimulator(noiseless(SpinSystem.chloroform()))
        sim.hadamard(0)
        plus0 = np.array([1, 0, 1, 0], dtype=complex) / np.sqrt(2)
        minus0 = np.array([1, 0, -1, 0], dtype=complex) / np.sqrt(2)
        assert max(sim.fidelity(plus0), sim.fidelity(minus0)) > 1 - 1e-10
        other = sim.copy()
        other.x(1)
        assert sim.probability("01") < 1e-12

    def test_merged_lines(self):
        # Equal couplings make two lines of the middle spin coincide.
        s = SpinSystem([-200.0, 0.0, 200.0], {(0, 1): 40.0, (1, 2): 40.0}, t2_s=0.5)
        sim = NMRSimulator(s)
        ro = sim.readout(1, n_points=1024)
        assert len(ro.lines) == 3
        assert any("|" in line.partner_bits for line in ro.lines)
        assert ro.bit == "0"

    def test_line_state(self):
        assert Line("0", 1.0, -0.3).state == "1"


# -------------------------------------------------------------- algorithms


class TestAlgorithms:
    @pytest.mark.parametrize("oracle", sorted(DEUTSCH_ORACLES))
    def test_deutsch(self, oracle):
        r = run_deutsch(oracle, n_points=1024)
        assert r.correct
        assert r.p_correct > 0.99

    def test_deutsch_errors(self):
        with pytest.raises(ValueError):
            run_deutsch("nope")
        with pytest.raises(ValueError):
            run_deutsch("constant_0", system=SpinSystem.chain(3))

    @pytest.mark.parametrize("item", GROVER_ITEMS)
    def test_grover(self, item):
        r = run_grover(item, n_points=1024)
        assert r.correct
        assert r.p_marked > 0.98
        assert r.duration_s > 0

    def test_grover_noiseless_is_exact(self):
        r = run_grover(
            "10", system=noiseless(SpinSystem.chloroform()), with_readout=False
        )
        assert_allclose(r.p_marked, 1.0, atol=1e-10)
        assert r.found == "10"

    def test_grover_errors(self):
        with pytest.raises(ValueError):
            run_grover("2")
        with pytest.raises(ValueError):
            run_grover("00", system=SpinSystem.chain(3))

    def test_pulse_error_lowers_success(self):
        good = run_grover("01", with_readout=False).p_marked
        bad = run_grover("01", pulse_error=0.08, with_readout=False).p_marked
        assert bad < good

    def test_dephasing_hurts_computing(self):
        x = np.logspace(-3, 2, 8)
        p = grover_success_vs_dephasing(x)
        assert np.all(np.diff(p) <= 1e-9)
        assert p[0] > 0.98
        assert_allclose(p[-1], 0.25, atol=1e-3)


# --------------------------------------------------------------- transport


class TestTransport:
    @pytest.mark.parametrize("n", [2, 3, 4])
    @pytest.mark.parametrize("gamma", [0.0, 0.3, 3.0, 100.0])
    def test_matches_core_model(self, n, gamma):
        eta_spin = spin_chain_yield(funnel_energies(n, 5.0), 1.0, gamma, 0.1, 0.01)
        H = hamiltonian_funnel(n, 5.0, 1.0)
        eta_core = analytical_yield(liouvillian(H, gamma, 0.1, 0.01), 0.1, n)
        assert_allclose(eta_spin, eta_core, rtol=1e-7, atol=1e-10)

    def test_noise_helps_transport(self):
        rates = np.logspace(-3, 3, 25)
        _, eta = transport_sweep(3, 5.0, rates)
        i = int(np.argmax(eta))
        assert 0 < i < len(rates) - 1
        assert eta[i] > 3 * eta[0]
        # Mismatch rule from the paper: gamma* ~ bias / (N - 1).
        assert 0.5 * 2.5 < rates[i] < 2.0 * 2.5

    def test_errors(self):
        with pytest.raises(ValueError):
            funnel_energies(1, 1.0)
        with pytest.raises(ValueError):
            spin_chain_yield([0.0, 0.0], 1.0, 0.1, 0.0, 0.0)


# --------------------------------------------------------------------- cli


class TestCli:
    def test_all_without_plots(self, capsys):
        assert nmr_cli.main(["all", "--no-plots", "--points", "4", "--spins", "2"]) == 0
        out = capsys.readouterr().out
        assert "BAD" not in out
        assert "best transport" in out
        out.encode("ascii")

    def test_plots_and_json(self, tmp_path, capsys):
        for cmd in ("spectrum", "deutsch", "grover"):
            assert nmr_cli.main([cmd, "--out", str(tmp_path)]) == 0
        assert nmr_cli.main(["sweep", "--out", str(tmp_path), "--points", "4"]) == 0
        for name in (
            "nmr_spectrum_3spins.png",
            "nmr_deutsch_spectra.png",
            "nmr_grover_spectra.png",
            "nmr_noise_sweep.png",
            "nmr_sweep.json",
        ):
            assert (tmp_path / name).exists()
        capsys.readouterr().out.encode("ascii")

    def test_bad_spins(self, capsys):
        assert nmr_cli.main(["spectrum", "--spins", "9", "--no-plots"]) == 2


# ------------------------------------------------------------------ qutip


def test_delay_matches_qutip():
    qutip = pytest.importorskip("qutip")
    s = SpinSystem([150.0, -90.0], {(0, 1): 40.0}, t1_s=(0.3, 0.5), t2_s=(0.1, 0.2))
    sim = NMRSimulator(s)
    sim.hadamard([0, 1])
    rho0 = sim.rho.copy()
    sim.delay(0.02)
    H = qutip.Qobj(s.hamiltonian())
    c_ops = [qutip.Qobj(c) for c in s.collapse_operators()]
    res = qutip.mesolve(
        H, qutip.Qobj(rho0), [0.0, 0.02], c_ops, options={"atol": 1e-12, "rtol": 1e-10}
    )
    assert_allclose(sim.rho, res.states[-1].full(), atol=1e-7)


def test_nmr_files_are_ascii():
    paths = list((REPO / "src" / "enaqt" / "nmr").glob("*.py"))
    paths += [REPO / "NMR_SIMULATOR.md", Path(__file__)]
    for p in paths:
        p.read_bytes().decode("ascii")
