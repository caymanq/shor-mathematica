# Simulating Shor's Algorithm in Mathematica

**PHSCS 230 Computational Physics term project**
Cayman Quinn and Livy Arbuckle

A self-contained Wolfram Language simulation of Shor's algorithm: a state vector of \(2^n\) complex amplitudes, gates as (sparse) matrices via `KroneckerProduct` / `SparseArray`, controlled modular exponentiation as a permutation, a quantum Fourier transform checked against Mathematica's `Fourier`, sampled measurement, continued-fraction period finding (`Convergents`), and `GCD` post-processing with retries. The core goal is factoring \(N = 15\) and \(N = 21\), with \(N = 35\) as a stretch.

> **Honesty note.** This repository's Wolfram code has not yet been run in desktop Mathematica or the Wolfram Engine (neither was available when the project was assembled). Every numerical result, histogram, and timing below comes from a line-for-line **Python / NumPy / SciPy mirror** in `python_check/`. The `.wl` file was parse-checked (177 top-level expressions) and partly evaluated in Mathics3, which confirmed the classical post-processing and most gate identities, but Mathics cannot run the quantum part (`Convergents`, `Fourier`, and parts of `KroneckerProduct` are missing). Treat the tables as Python-measured until you run Section 8 in Mathematica.

## Conventions

- **Qubit order is big-endian**, the same convention `KroneckerProduct` uses: qubit 1 is the leftmost tensor factor and the most significant bit. The basis state \(\lvert b_1 b_2 \cdots b_n\rangle\) has 0-based index \(i = \sum_k b_k 2^{n-k}\), which is position \(i+1\) in a Mathematica list.
- **Shor registers.** \(\lvert x\rangle_{\text{count}}\) (\(m\) qubits, qubits \(1..m\)) \(\otimes\) \(\lvert y\rangle_{\text{work}}\) (\(w\) qubits, qubits \(m+1..m+w\)), with index \(x\cdot 2^w + y\). Here \(w = \lceil\log_2 N\rceil\) and \(m = 2w\), so \(N=15\) uses \(8+4=12\) qubits, \(N=21\) uses 15, and \(N=35\) uses 18.
- **`nN`, not `N`.** `N`, `C`, `D`, `E`, and `I` are protected built-ins, so the integer being factored is always called `nN`.
- **QFT sign and normalization** match Mathematica's default `Fourier` (`FourierParameters -> {0, 1}`):
  \[
  \mathrm{QFT}\lvert x\rangle = \frac{1}{\sqrt{M}}\sum_{k=0}^{M-1} e^{+2\pi i\, xk/M}\lvert k\rangle,\qquad M=2^m.
  \]
  So `Fourier[u] == qftMatrix[m].u` and `InverseFourier[u]` is \(\mathrm{QFT}^\dagger u\).

**Qubit-order difference vs. the textbook figure.** In the attached / textbook phase-estimation diagram, the *top* counting wire controls \(U\), so that wire is the least-significant bit of \(x\). The simulation and `shorCircuitDiagram` use the opposite order: the *bottom* counting wire holds the LSB and controls \(U^{2^0}\). Both circuits are equivalent; the labels in `shor15_circuit_python.png` make the simulation's convention explicit.

## File map

| Path | What it is |
|---|---|
| `shor.wl` | All Wolfram Language code, sectioned (see below). Open in Mathematica or run with `Get["shor.wl"]`. |
| `shor.nb` | The same code split into notebook cells (generated from `shor.wl`). If the notebook misbehaves, use `shor.wl` directly. |
| `qpe_circuit_textbook_python.png` | Textbook QPE / order-finding circuit (Python/matplotlib stand-in for Mathematica `Graphics`). |
| `shor15_circuit_python.png` | The circuit the simulation actually runs for \(N=15\), \(a=7\), with modular multipliers on the boxes. |
| `hist_N15_a7_python.png`, `hist_N21_a2_python.png`, `hist_N30_a7_python.png`, `hist_N35_a2_python.png` | Exact \(P(x)\) and sampled histograms. Red dashed lines mark \(x = k\cdot 2^m/r\). |
| `python_check/` | NumPy/SciPy mirror used for testing: `shor_reference.py`, `run_checks.py`, `run_forced.py`, `scale_one.py`, `make_figures.py`, `wl_to_nb.py`, plus `results.json` and `scaling_python_measured.jsonl`. |

### Sections of `shor.wl`

0. **Conventions** — qubit order, register layout, the `nN` naming rule.
1. **Single-qubit gates** — `HGate`, `XGate`, `YGate`, `ZGate`, `SGate`, `TGate`, `Rx`, `Ry`, `Rz`, `PGate[φ]`, `U3[θ,φ,λ]`, plus symbolic unitarity checks and identities (`HZH == X`, `Rz(π) == -I Z`, and so on).
2. **Multi-qubit helpers** — `onQubits`, `embed`, `controlled`, `cnot`, `cphase`, `swap`, `basisKet` (sparse Kronecker products).
3. **Quantum Fourier transform** — `qftMatrix`, gate-level QFT (`qftSpecs` / `specToGate`), check against `Fourier` / `InverseFourier`.
4. **Circuit visualization** — `drawCircuit`, `qpeTextbookCircuit` (the textbook figure), `shorCircuitDiagram` (the simulated circuit).
5. **Shor's algorithm** — sparse modular-exponentiation permutation, controlled \(U^{2^j}\), two engines (`"Matrix"` and `"Fast"`), measurement, `Convergents` period finding, GCD post-processing with retries (odd \(r\), \(a^{r/2}\equiv -1\pmod N\), lucky \(\gcd(a,N)>1\)), histograms, and an optional random-phase noise model.
6. **Scaling** — runtime and memory versus qubit count, compared with classical trial division.
7. **Optional Wolfram Quantum Framework** — commented-out notes only. Operator names are **untested**; check the paclet docs for your Mathematica version before relying on them.
8. **Run everything** — gate/QFT/modexp checks, factorizations, histograms, and the scaling table. Writes Mathematica-rendered PNGs next to the file (`qpe_circuit_textbook.png`, `shor15_circuit.png`, `hist_N*.png`).

## How to run in Mathematica

From a notebook whose working directory is this folder, or from the command line with `wolframscript`:

```wolfram
Get["shor.wl"]
```

That evaluates Section 8 and writes the Mathematica PNGs beside the package.

You can also open `shor.wl` or `shor.nb` and evaluate section by section. Useful entry points:

```wolfram
gateChecks[]
qftChecks[]
shorFactor[15, "Bases" -> {7}]     (* force the quantum path with a = 7 *)
shorFactor[21, "Bases" -> {2}]
shorFactor[30]                     (* even: classical preprocessing pulls out 2 *)
factorCompletely[30]
outcomeHistogram[7, 15]
```

**Warnings**

- Section 8's scaling table includes the 24-qubit Matrix-engine case (\(N=143\)). In the Python mirror that case took about **6 minutes** and peaked around **2.2 GB**. Mathematica may be slower. Trim `{143, 2}` from the `"Matrix"` call if you do not want to wait, or raise the `maxSeconds` cutoff (it already stops after the first case over 120 s, but a single 24-qubit Matrix run can exceed that by a lot).
- The Fast engine permutes indices in the state array and applies `InverseFourier` down each column; it is much cheaper. The Matrix engine is the one the course proposal describes (sparse \(2^n\times 2^n\) gates, applied one at a time).
- Section 7 (Wolfram Quantum Framework / Mathematica 14 paclet) is optional commentary only and has not been tested.

To regenerate the Python figures and numbers (optional):

```bash
cd python_check
python3 run_checks.py
python3 run_forced.py
python3 make_figures.py
```

## Results (Python-measured)

These numbers come from `python_check/`, not from a Mathematica run. The two engines agreed to \(\sim 10^{-15}\) on \(N=15\) and \(N=21\).

### Factorizations

| \(N\) | Qubits | Path | Period / notes | Factors |
|---|---|---|---|---|
| 15 | 12 | Forced \(a=7\) (quantum order finding) | \(r=4\). Peaks of \(P(x)=1/4\) at \(x=0,64,128,192\). A sample run needed 3 shots (\(x=0\) and \(128\) were useless; \(x=64/256=1/4\) gave \(r=4\)). | \(\{3,5\}\) |
| 15 | 12 | Random \(a\) | Often finishes classically: \(\gcd(a,15)>1\). Over 200 driver runs, 70% were lucky gcds (mean 0.73 quantum runs, max 5). | \(\{3,5\}\) |
| 21 | 15 | Forced \(a=2\) | \(r=6\) does not divide \(1024\), so peaks sit near \(k\cdot 1024/6\). A sample run found \(x=853/1024\to r=6\) on the 4th try. Exact per-shot success \(0.331\). | \(\{3,7\}\) |
| 30 | — | Standard Shor preprocessing | \(30\) is even, so the factor \(2\) is removed classically. The quantum part then runs on \(15\). `factorCompletely[30]` returns \(\{2,3,5\}\). | \(\{2,15\}\) then \(\{2,3,5\}\) |
| 30 | 15 | Forced order finding on \(30\) itself, \(a=7\) | \(r=4\). Peaks of \(0.25\) at \(x=0,256,512,768\). Exact per-shot success \(0.5\). The gcds are \(6\) and \(10\) (proper divisors, not primes). Every coprime base gives \(\{6,10\}\) except \(a=29\) (\(a^{r/2}\equiv -1\)). | \(\{6,10\}\) |
| 35 | 18 | Forced \(a=2\) (stretch goal) | \(r=12\). A sample run got \(x=1195/2048\to\{5,7\}\) on the 2nd try. Exact per-shot success \(0.331\). | \(\{5,7\}\) |

Per-shot success for every coprime base (exact \(P(x)\) summed over shots that already yield a nontrivial factor):

- **\(N=15\):** \(0.5\) for \(a=2,4,7,8,11,13\); \(0\) for \(a=14\) (\(a^{r/2}\equiv -1\pmod{15}\)).
- **\(N=21\):** \(0.5\) for \(a=8,13\); \(0.331\) for \(a=2,10,11,19\); \(0\) for \(a=4,5,16,17,20\) (odd \(r\), or \(a^{r/2}\equiv -1\)).

### Phase-noise stretch (Python-measured)

Random \(R_z\)-type kicks of rms \(\sigma\) on the counting register before \(\mathrm{QFT}^\dagger\), \(N=15\), \(a=7\):

| \(\sigma\) | 0 | 0.1 | 0.3 | 0.5 | 1.0 | 2.0 |
|---|---|---|---|---|---|---|
| Per-shot success | 0.50 | 0.50 | 0.48 | 0.44 | 0.33 | 0.21 |

For \(N=21\), \(a=2\), the same sweep starts at \(0.331\) and falls to \(0.167\) at \(\sigma=1\).

### Scaling (Python-measured)

One core, a 16 GB machine with about 3 GB free. About 52 MB of each RSS figure is the Python interpreter itself. Trial division stays well under a microsecond.

| \(N\) | Qubits \(3\lceil\log_2 N\rceil\) | Fast engine | Matrix engine (sparse gates) | Peak RSS, Fast / Matrix | Trial division |
|---|---|---|---|---|---|
| 15 | 12 | 0.001 s | 0.19 s | 53 / 58 MB | 0.07 µs |
| 21 | 15 | 0.004 s | 0.55 s | 54 / 148 MB | 0.07 µs |
| 35 | 18 | 0.026 s | 2.2 s | 62 / 98 MB | 0.10 µs |
| 77 | 21 | 0.16 s | 24 s | 118 / 346 MB | 0.2 µs |
| 143 | 24 | 1.3 s | 343 s | 0.57 / 2.2 GB | 0.25 µs |
| 323 | 27 | not run (the state alone is 2 GB) | not run | — | — |

The Matrix engine is roughly \(10\times\) slower for every 3 extra qubits and becomes impractical past 24. Neither engine was run at 27 qubits.

## Circuit and histograms

Textbook quantum phase estimation / order-finding layout (top wire controls \(U\); this is the figure the course proposal attached):

![Textbook QPE circuit](qpe_circuit_textbook_python.png)

The circuit the simulation actually runs for \(N=15\), \(a=7\). The *bottom* counting wire is the LSB and controls \(U^{2^0}\) (multiply-by-7 mod 15). Higher wires control \(U^{2^j}\); once \(7^{2^j}\equiv 1\pmod{15}\) the box is a multiply-by-1:

![Shor circuit for N=15, a=7](shor15_circuit_python.png)

Exact \(P(x)\) and 4000 sampled shots. Red dashed lines are the ideal peak locations \(x = k\cdot 2^m/r\).

**\(N=15\), \(a=7\), \(r=4\).** Four equal peaks, since \(r\) divides \(2^8=256\):

![Histogram N=15 a=7](hist_N15_a7_python.png)

**\(N=21\), \(a=2\), \(r=6\).** Peaks near \(k\cdot 1024/6\); side lobes appear because \(r\) does not divide \(2^{10}\):

![Histogram N=21 a=2](hist_N21_a2_python.png)

**\(N=30\) forced, \(a=7\), \(r=4\).** Order finding run directly on 30 (15 qubits), not the classically preprocessed 15:

![Histogram N=30 a=7](hist_N30_a7_python.png)

**\(N=35\), \(a=2\), \(r=12\)** (stretch goal, 18 qubits):

![Histogram N=35 a=2](hist_N35_a2_python.png)

## License / course use

Written for a BYU PHSCS 230 term project. Not a published software package; use and share as the course allows.
