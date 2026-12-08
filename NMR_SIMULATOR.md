# NMR quantum computer simulator

`enaqt.nmr` simulates a small NMR quantum computer, noise included, on an
ordinary PC. Nuclear spins in a molecule are the qubits, radio-frequency
pulses are the single-qubit gates, waiting while the J coupling acts is the
two-qubit gate, and the answer is read from the spectrum, just as in the
1998 NMR experiments that ran the first quantum algorithms.

It also answers a question that comes straight out of the ENAQT paper: if
noise can help transport, can it help computing? The `sweep` command turns
up the same dephasing on both jobs and shows the answer is no. Noise helps
the excitation get through a mismatched chain, and it only ever hurts the
algorithm.

![noise sweep](figures/nmr/nmr_noise_sweep.png)

## What it models

| Piece | How it is simulated |
|-------|---------------------|
| Qubits | 1 to 5 spin-1/2 nuclei, `|0>` = spin up, `|1>` = spin down |
| Hamiltonian | Rotating frame, weak coupling: chemical-shift offsets plus `J Iz Iz` terms |
| Noise | T1 (relaxation towards `|0>`), T2 (dephasing), optional extra dephasing for sweeps, optional flip-angle error on every pulse |
| Dynamics | Exact Lindblad master equation on the full density matrix |
| Single-qubit gates | Instantaneous hard pulses about any axis in the xy-plane; z turns are built from x and y pulses |
| Two-qubit gates | A J-coupling delay wrapped in 180-degree refocusing pulses. The pulses follow Walsh sign patterns, so every offset and every coupling except the chosen one cancels exactly, for any number of spins |
| Readout | The free induction decay the coil would record, its spectrum, and the standard NMR readout: a 90-degree pulse, then a positive line means `|0>` and a negative line means `|1>`, with one line per state of the partner spins |
| Default molecule | 13C-labelled chloroform, J = 215 Hz (the Chuang, Gershenfeld and Kubinec 1998 Grover molecule); offsets and T1/T2 are illustrative values of the right order |

Starting state: the pseudo-pure state `|00...0>`. A real sample starts
thermal, with a polarisation of about 1e-5, and averaging tricks turn its
deviation into a pseudo-pure state. That scales every signal down by the same
tiny factor but leaves the spectra and the logic unchanged.

## Demos

```
python -m enaqt.nmr spectrum --spins 3   # J-split multiplets after a 90-degree pulse
python -m enaqt.nmr deutsch              # Deutsch-Jozsa, all four oracles
python -m enaqt.nmr grover               # Grover search, all four marked items
python -m enaqt.nmr sweep                # same noise on transport and on Grover
python -m enaqt.nmr all                  # everything (about 20 s)
```

Options: `--out FOLDER` (default `nmr_output`), `--no-plots`,
`--pulse-error 0.05` (5% flip-angle error), `--points 23` (sweep points).
Everything printed is plain ASCII. Figures (PNG) and a JSON summary go to the
output folder.

What you should see:

- **Deutsch-Jozsa**: the 13C spectrum shows one positive line for a constant
  oracle and one negative line for a balanced one, after a single oracle
  call. P(correct) is about 0.997 with chloroform's relaxation.
- **Grover**: one iteration finds the marked item, read from the signs of
  the 13C and 1H lines. P(marked) is about 0.993; the rest is T2 decay during
  the two 2.3 ms J-coupling delays.
- **Sweep**: x axis is dephasing rate divided by coupling strength (`2 pi J`
  for the gates, the hopping `Delta` for transport).
  - Transport through a 4-spin funnel (total bias 5, the paper's rates
    kappa = 0.1 and Gamma = 0.01) rises from 0.07 to a peak of 0.66 at about
    1.8 x the coupling, close to the paper's mismatch rule bias/(N-1) = 1.67,
    then falls again (Zeno freezing).
  - Grover success falls from 0.99 to 0.25, a random guess, and never comes
    back up.

## The ENAQT link

`enaqt.nmr.transport` writes the paper's model in spin language: one flipped
spin hops along a chain through a flip-flop coupling, the offsets are the
site energies, T2-type dephasing is the noise, and a fast-relaxing spin at
the end is the trap. It is computed independently of `enaqt.core` (full
`2^N` Hilbert space, time-integrated with a matrix exponential, instead of
one linear solve in the one-excitation space), and the tests check that the
two agree to 1e-7 for N = 2 to 4 and dephasing from 0 to 100.

## Use it from Python

```python
from enaqt.nmr import NMRSimulator, SpinSystem

mol = SpinSystem.chloroform()          # or SpinSystem.chain(4), or your own
sim = NMRSimulator(mol, pulse_error=0.0)
sim.hadamard([0, 1])
sim.cz(0, 1)
sim.delay(0.01)                        # 10 ms of free evolution with noise
print(sim.populations())
ro = sim.readout(0)                    # spectrum of qubit 0
print(ro.bit, [(l.partner_bits, l.frequency_hz, l.amplitude) for l in ro.lines])
```

Your own molecule: `SpinSystem(offsets_hz=[...], couplings_hz={(0, 1): J01,
...}, t1_s=[...], t2_s=[...])`. Up to 5 spins runs in seconds; each extra
spin multiplies the work by about 16.

## Run it on Windows

You need Python 3.10 or newer from python.org (tick "Add python.exe to PATH"
in the installer) and Git for Windows. In PowerShell:

```
git clone https://github.com/GrandMastaShake/enaqt-open-quantum-chains.git
cd enaqt-open-quantum-chains
git checkout nmr-simulator
py -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
pip install -e . pytest
python -m enaqt.nmr all
pytest tests/test_nmr.py
```

If PowerShell refuses to run `Activate.ps1`, run
`Set-ExecutionPolicy -Scope CurrentUser RemoteSigned` once, or use
`.venv\Scripts\activate.bat` from a Command Prompt instead. The figures land
in `nmr_output\` inside the repo folder. Once this branch is merged, skip the
`git checkout` line.

The simulator runs on the CPU with numpy and scipy; it does not need the
GPU. QuTiP is optional and only used by one cross-check test
(`pip install qutip` to run it).

## Limits

- Pulses are instantaneous and perfectly selective; real selective pulses
  take time and touch neighbouring lines.
- Weak coupling only (the `Iz Iz` form of J); strongly coupled homonuclear
  spins need the full `I.I` term.
- Relaxation is uncorrelated between spins (no cross-relaxation or
  correlated noise).
- Line amplitudes come from a least-squares fit at the known line
  frequencies and decay rates; a partner spin relaxing during the
  acquisition lowers them a few percent (you will see 0.97 instead of 1).
