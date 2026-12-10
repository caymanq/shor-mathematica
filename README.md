# Simulating Shor's Algorithm in Mathematica

**PHSCS 230 Computational Physics term project**
Cayman Quinn and Livy Arbuckle

`shor.nb` is a Mathematica notebook that simulates Shor's algorithm on a classical state vector. It defines the basic gates, builds the modular-exponentiation gate as a permutation, applies the inverse QFT, measures the counting register, recovers the period with continued fractions (`Convergents`), and extracts factors with Euclid's algorithm, retrying with other bases when needed. A final section, **The Math in Dirac Notation**, walks through the algorithm step by step.

## Honesty note: what was checked, and how

There was no Mathematica license on the machine where the notebook was fixed, so **`shor.nb` has not been run in desktop Mathematica or the Wolfram Engine.** It was checked in two other ways:

- **Python mirror** (`python_check/mirror.py`): a faithful translation of the fixed notebook's functions (same register order, same QFT sign, same continued-fraction and retry logic). It ran the full algorithm on many inputs. See the table below.
- **Mathics3 10.0.1** (`mathics_check/`): loaded the notebook file itself and confirmed it parses as a `Notebook` (120 top-level cells). The code cells were also run as linear code, with small test-only stand-ins for built-ins Mathics3 lacks (`Convergents`, `InverseFourier`, `Unitize`, `ArrayReshape`, `MultiplicativeOrder`) or handles badly (sparse `KroneckerProduct`). Mathics3 confirmed the modular-multiplication and modular-exponentiation permutations, the classical post-processing, classical preprocessing, and edge-case handling. Its default 4096-iteration limit and slowness stopped it from running the 12-qubit quantum part (N = 15) in a reasonable time.

Please open `shor.nb` in Mathematica and evaluate it cell by cell once to confirm it runs there.

## Bugs fixed in the notebook

All fixes change code only. Every comment is unchanged (64 comments, same text and order), and all 12 of the original input cells are kept in the same order.

| Where (input cell, by its leading comment) | Problem | Fix |
|---|---|---|
| `(*defined quantum states*)` cell | Its test calls `SingleQubitGate`, which was never defined. | Added `SingleQubitGate[U_, target_, n_]`. |
| `(*quantum modular exponentiation register*)` | `ModularMultiplicationGate` had no body. Its `Module` held only a placeholder (`\:e000…`), so nothing was computed. | Filled in the body: a sparse permutation that maps \(\lvert y\rangle \to \lvert a y \bmod N\rangle\) for \(y < N\) and leaves \(y \ge N\) fixed. It returns `$Failed` when \(\gcd(a,N) \ne 1\). |
| `(*now let us construct a general quantum modular exponentiation gate*)` | `ModularExponentiationGate` had no body (same placeholder). | Filled it in as a product of controlled modular multiplications by \(a^{2^{m-j}}\), one per counting qubit. |
| `(*for the general function*)` | `ModularExponentiationRegister` had a placeholder local-variable list, and an unmatched `(` before `QFTGate` made the cell a syntax error. | Added `Module[{u, psi}, …]` and removed the stray `(`. |
| `(* inverse analytical QFT*)` | The test cell `(*test 2 *)` calls `ApplyRegisterInverseQFT`, which was never defined. | Added it: it applies \(\mathrm{QFT}^\dagger\) to the counting register only. It uses `InverseFourier` for machine-precision states and the exact inverse-QFT matrix otherwise. |
| `(*Extract factors using the recovered quantum period*)` | `ShorAlgorithm` calls `ClassicalPreprocessing` and `QuantumPeriodFindingFast`, which were never defined. | Added both (see below), plus the size cap `$ShorMaxQubits = 24`. |
| `(*.Complete automated Shor's algorithm*)` | `Return[]` inside `Do` only exits the loop. After a successful factorization, execution continued to "Factorization unsuccessful" and the function returned `$Failed`. | Wrapped the loop in `Catch` and changed the two `Return`s to `Throw`. The result is returned after the loop. Also added a definition for non-integer input and a new `ShorFactorComplete` that factors completely. |
| Test cell `(*test 2 *)` | Saved output cells showed unevaluated expressions (`MeasureCountingRegister[ApplyRegisterInverseQFT[…]]`), meaning the test had failed when it was run. | Removed those two stale output cells. The test input cell itself is unchanged and should now evaluate. |

### Functions added

- **`ClassicalPreprocessing[num]`** handles the easy cases before any quantum step: primes return `{num}`, even numbers return `{2, num/2}`, and perfect powers return `{b, num/b}`. Otherwise it returns `$Failed`, and the quantum period finding runs.
- **`QuantumPeriodFindingFast[a, num, maxShots, verbose]`** computes the counting-register probabilities the same way the gate version does, but without building the \(2^{m+n}\times 2^{m+n}\) gate matrix. It builds the state column by column from \(a^x \bmod N\) and applies `InverseFourier` down each column. It draws `maxShots` samples and passes them to `RecoverPeriodMultiple`.
- **Size cap.** The full register has \(m + n = \lceil\log_2 N^2\rceil + \lceil\log_2 N\rceil\) qubits. If that is more than `$ShorMaxQubits` (24), the counting register is shortened and a warning is printed. If even \(m = n\) would not fit, i.e. for odd composite \(N\) from \(2^{12}+1 = 4097\) up, the function prints a message and returns `$Failed`.
- **`ShorFactorComplete[num]`** calls `ShorAlgorithm` repeatedly on each factor until only primes remain.
- **Non-integer input** (for example `2.5` or `"15"`) prints "Invalid input: enter an integer N > 1." and returns `$Failed`.

## Conventions

- **Big-endian qubit order**, the order `KroneckerProduct` uses: qubit 1 is the leftmost factor and the most significant bit.
- **Registers:** counting register (m qubits) \(\otimes\) work register (n qubits), with index \(x\,2^n + y\). `RegisterSizes[num]` returns \(\{m, n\} = \{\lceil\log_2 N^2\rceil, \lceil\log_2 N\rceil\}\), so N = 15 uses 8 + 4 = 12 qubits.
- **QFT sign:** `QFTGate[m]` has entries \(e^{+2\pi i k x/Q}/\sqrt{Q}\), and `InverseQFTGate[m]` is its conjugate transpose. `InverseFourier` has the same sign as the inverse QFT.
- **Names:** the number to factor is `num` (= N), the base is `a`, and a measured counting-register value is `k`.

## Notebook layout (input cells, in order)

1. `(*defined quantum states*)`: states, Pauli/H/phase/rotation gates, controlled gates, basis kets, measurement, `RegisterSizes`.
2. `(*quantum modular exponentiation register*)`: `InitializeModularRegister`, `UniformRegister`, `PrepareModularRegister`, `ModularMultiplicationGate`.
3. `(*now let us construct a general quantum modular exponentiation gate*)`: `ModularExponentiationGate`.
4. `(*for the general function*)`: `ModularExponentiationRegister`, `QFTGate`.
5. `(* inverse analytical QFT*)`: `InverseQFTGate`, `ApplyQFT`, `ApplyInverseQFT`, `ApplyRegisterInverseQFT`.
6. `(*Controlled phase rotation between arbitrary qubits*)`: controlled phase and controlled Rk gates.
7. `(*Quantum measurement and period recovery*)`: `CountingRegisterProbabilities`, `MeasureCountingRegister`.
8. `(*test 2 *)`: a = 2, N = 15, m = 3, n = 4 test run.
9. `(*Collapse the state after measuring k*)`: `CollapseCountingRegister`.
10. `(*Extract potential periods*)`: `PeriodCandidates`, `ValidPeriodQ`, `ReducePeriod`, `RecoverPeriod`, `RecoverPeriodMultiple`, and the Euclid GCD functions.
11. `(*Extract factors using the recovered quantum period*)`: `FactorsFromPeriod`, `$ShorMaxQubits`, `ClassicalPreprocessing`, `QuantumPeriodFindingFast`.
12. `(*.Complete automated Shor's algorithm*)`: `ShorAlgorithm`, `ShorFactorComplete`.
13. **The Math in Dirac Notation** (new section), with subsections 1. Intuition, 2. Definitions, 3. Derivation (Steps 0–9), 4. Numerical example: N = 15, a = 7 (static formulas plus live code cells that use the functions above), and 5. Interpretation. The formulas are `DisplayFormula` cells in `TraditionalForm`.

## How to run

Open `shor.nb` in Mathematica and evaluate the input cells from top to bottom (Evaluation ▸ Evaluate Notebook). Then run, for example:

```wolfram
ShorAlgorithm[15]
ShorAlgorithm[21]
ShorAlgorithm[30]          (* even: handled by classical preprocessing *)
ShorAlgorithm[9]           (* prime power: classical preprocessing *)
ShorFactorComplete[1001]   (* -> {7, 11, 13} *)
```

The live numerical example in the Dirac section uses `nExample` and `aExample` (15 and 7 by default). Change them and re-evaluate. Keep `nExample` small there (about 35 or less, i.e. up to 17 qubits), because those cells build the full gate matrix.

## Results (Python mirror of the fixed notebook)

Every row is **Python-measured**, from `python_check/mirror.py`. "Path" counts how the successful run ended over 10 runs: *quantum* means period finding, *gcd* means a lucky \(\gcd(a, N) > 1\), and *classical* means classical preprocessing.

| N | ShorAlgorithm result | Passed | Path | ShorFactorComplete |
|---|---|---|---|---|
| 15 | {3, 5} | 10/10 | quantum 4, gcd 6 | {3, 5} |
| 21 | {3, 7} | 10/10 | quantum 6, gcd 4 | {3, 7} |
| 33 | {3, 11} | 10/10 | quantum 6, gcd 4 | {3, 11} |
| 35 | {5, 7} | 10/10 | quantum 1, gcd 9 | {5, 7} |
| 39 | {3, 13} | 10/10 | quantum 4, gcd 6 | {3, 13} |
| 51 | {3, 17} | 10/10 | quantum 5, gcd 5 | {3, 17} |
| 55 | {5, 11} | 10/10 | quantum 6, gcd 4 | {5, 11} |
| 77 | {7, 11} | 10/10 | quantum 7, gcd 3 | {7, 11} |
| 91 | {7, 13} | 10/10 | quantum 8, gcd 2 | {7, 13} |
| 105 | {7, 15} | 10/10 | quantum 3, gcd 7 | {3, 5, 7} |
| 143 | {11, 13} | 10/10 | quantum 7, gcd 3 | {11, 13} |
| 221 | {13, 17} | 10/10 | quantum 9, gcd 1 | {13, 17} |
| 255 | {3, 85} | 10/10 | quantum 2, gcd 8 | {3, 5, 17} |
| 391 | {17, 23} | 10/10 | quantum 8, gcd 2 | {17, 23} |
| 1001 | {7, 143} | 10/10 | quantum 9, gcd 1 | {7, 11, 13} |
| 4087 | {61, 67} | 10/10 | quantum 9, gcd 1 | {61, 67} |
| 2, 3, 7, 97 (prime) | {N} | 10/10 | classical | {N} |
| 4, 6, 30, 60 (even) | e.g. 30 → {2, 15} | 10/10 | classical | full prime factors |
| 9, 25, 27, 49, 121 (prime powers) | e.g. 27 → {3, 9} | 10/10 | classical | full prime factors |
| 1, 0, −15, 2.5, "15" | `$Failed` + "Invalid input." | 10/10 (rejected) | – | `{}` or `$Failed` |

Quantum period finding with a fixed base, 20 trials each with 20 shots (Python-measured):

| N | a | qubits (m + n) | true r | r recovered |
|---|---|---|---|---|
| 15 | 2 | 8 + 4 | 4 | 20/20 |
| 21 | 2 | 9 + 5 | 6 | 20/20 |
| 33 | 5 | 11 + 6 | 10 | 20/20 |
| 35 | 2 | 11 + 6 | 12 | 20/20 |
| 39 | 2 | 11 + 6 | 12 | 20/20 |
| 51 | 2 | 12 + 6 | 8 | 20/20 |
| 55 | 2 | 12 + 6 | 20 | 20/20 |
| 77 | 2 | 13 + 7 | 30 | 20/20 |
| 91 | 2 | 14 + 7 | 12 | 20/20 |
| 221 | 2 | 16 + 8 | 24 | 20/20 |
| 4087 | 2 | 12 + 12 | 660 | 20/20 |

Gate-level checks (Python): the circuit-built `ModularExponentiationGate` equals the direct permutation \(\lvert x\rangle\lvert y\rangle \to \lvert x\rangle\lvert a^x y \bmod N\rangle\) for (N, a) = (15, 7), (15, 2), (21, 2), (35, 2). The counting-register probabilities from the full gate route and from the fast route agree to within \(10^{-14}\). The N = 15, a = 7 peaks are at k = 0, 64, 128, 192, each with probability 0.25.

Mathics3 checks: `ModularExponentiationGate[7, 15, m = 2, n = 4]` equals the direct permutation; `U_7` mod 15 acts correctly; the cell-0 Bell test gives \((1, 0, 0, 1)/\sqrt{2}\); `PeriodCandidates`/`RecoverPeriod`/`RecoverPeriodMultiple` give r = 4 for 192/256 and recover r = 4 from {128, 64}; `ClassicalPreprocessing` and the edge cases behave as in the table. In Mathics3, `ShorAlgorithm` on 21 gave {3, 7}, and on 35 gave {5, 7}. The full 12-qubit quantum runs for N = 15 did not finish in Mathics3 (see the honesty note). All 100 formula and text cells of the new Dirac-notation section were parsed by Mathics3 without box-syntax errors (`mathics_check/t7_dirac_formulas.m`).

## Files

| Path | What it is |
|---|---|
| `shor.nb` | The notebook (fixed), including the new Dirac-notation section. |
| `python_check/` | Python mirror of the notebook (`mirror.py`), the test script (`run_tests.py`), and its results (`results.json`). |
| `mathics_check/` | Mathics3 test scripts, the linear-code copy used for Mathics3 (with the test-only stand-ins), and the saved outputs. |
