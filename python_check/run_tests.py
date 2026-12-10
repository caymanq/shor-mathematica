import json, math, random, time
import numpy as np
from sympy import n_order, factorint
from mirror import *

out = {}
# 1. gate-level checks: circuit-built modexp == direct permutation; full route == fast route; QFT convention
checks = {}
for (a, N) in [(7, 15), (2, 15), (2, 21), (2, 35)]:
    m, n = RegisterSizes(N)
    G = ModularExponentiationGate(a, N, m, n)
    dim = 2 ** (m + n)
    direct = np.zeros(dim, dtype=int)
    for x in range(2 ** m):
        for y in range(2 ** n):
            direct[x * 2 ** n + y] = x * 2 ** n + ((pow(a, x, N) * y) % N if y < N else y)
    Gc = G.tocoo()
    perm_ok = (G.nnz == dim) and all(direct[c] == r for r, c in zip(Gc.row, Gc.col)) and np.allclose(Gc.data, 1)
    psi2 = ModularExponentiationRegister(a, N, m, n)
    state_ok = all(abs(psi2[x * 2 ** n + pow(a, x, N)] - 1 / math.sqrt(2 ** m)) < 1e-12 for x in range(2 ** m))
    full = CountingRegisterProbabilities(ApplyRegisterInverseQFT(psi2, m, n), m, n)
    fast = counting_probabilities_fast(a, N, m)
    checks[f"N={N},a={a}"] = dict(m=m, n=n, modexp_is_correct_permutation=bool(perm_ok),
        state_after_modexp_ok=bool(state_ok), max_abs_diff_full_vs_fast=float(np.max(np.abs(full - fast))),
        prob_sum=float(full.sum()))
q = QFTGate(5); u = np.random.default_rng(0).normal(size=32) + 0j
checks["QFTGate == Mathematica Fourier (ifft*sqrtQ)"] = bool(np.allclose(q @ u, np.fft.ifft(u) * math.sqrt(32)))
checks["InverseQFTGate == Mathematica InverseFourier (fft/sqrtQ)"] = bool(np.allclose(InverseQFTGate(5) @ u, np.fft.fft(u) / math.sqrt(32)))
checks["QFTGate unitary"] = bool(np.allclose(q.conj().T @ q, np.eye(32)))
# N=15 a=7 peaks
p = counting_probabilities_fast(7, 15, 8)
checks["N=15,a=7 peaks (k:P>0.01)"] = {int(k): round(float(p[k]), 6) for k in np.nonzero(p > 0.01)[0]}
out["gate_checks"] = checks

# 2. quantum period finding per N with fixed bases
rng = random.Random(2026)
rows = []
for N in [15, 21, 35, 33, 39, 51, 55, 77, 91, 143, 221, 255, 391, 1001, 4087]:
    m, n = RegisterSizes(N)
    bases = [a for a in range(2, N) if math.gcd(a, N) == 1][:40]
    # pick the first base with even order and nontrivial root (a 'useful' base), and also base 2
    useful = next(a for a in bases if n_order(a, N) % 2 == 0 and pow(a, n_order(a, N) // 2, N) != N - 1)
    for a in sorted(set([2, useful])):
        if math.gcd(a, N) != 1: continue
        true_r = n_order(a, N)
        succ = 0; trials = 20; rs = []
        for t in range(trials):
            info = {}
            r = QuantumPeriodFindingFast(a, N, 20, rng, info)
            rs.append(r); succ += (r == true_r)
        fac = FactorsFromPeriod(a, N, true_r)
        rows.append(dict(N=N, a=a, m=info["m"], n=info["n"], qubits=info["m"] + info["n"], true_r=true_r,
                         r_recovered_mode=max(set(rs), key=rs.count), period_success=f"{succ}/{trials}",
                         FactorsFromPeriod=fac))
out["period_finding"] = rows

# 3. full ShorAlgorithm + ShorFactorComplete
rng = random.Random(7)
full = []
for N in [15, 21, 35, 33, 39, 51, 55, 77, 91, 105, 143, 221, 255, 391, 1001, 4087,
          4, 6, 30, 60, 2, 3, 7, 97, 9, 25, 27, 49, 121, 1, 0, -15]:
    t0 = time.time(); res = []; logs = []
    for t in range(10):
        log = []
        res.append(ShorAlgorithm(N, rng, log=log)); logs.append(log)
    ok = []
    for r in res:
        if r == "INVALID": ok.append(N < 2)
        elif r is None: ok.append(False)
        else: ok.append(math.prod(r) == N and (len(r) == 1 or all(1 < f < N for f in r)))
    paths = {}
    for lg in logs:
        if lg: paths[lg[-1][0]] = paths.get(lg[-1][0], 0) + 1
    fc = ShorFactorComplete(N, rng)
    want = [] if N < 2 else sorted(p for p, e in factorint(N).items() for _ in range(e))
    full.append(dict(N=N, ShorAlgorithm_example=str(res[0]), ShorAlgorithm_pass=f"{sum(ok)}/10",
                     final_path_counts=paths, ShorFactorComplete=str(fc), complete_ok=(fc == want) or (N < 2 and fc in ([], "INVALID")),
                     secs=round(time.time() - t0, 2)))
out["shor_full"] = full
# non-integer
out["non_integer"] = {"2.5": ShorAlgorithm(2.5, rng), "'15'": ShorAlgorithm("15", rng)}
json.dump(out, open("results.json", "w"), indent=1)
print(json.dumps(out, indent=1))
