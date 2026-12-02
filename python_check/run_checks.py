from shor_reference import *
import shor_reference as R
rng = random.Random(2026)
out = {}
def unitary(m): m = m.toarray() if sp.issparse(m) else m; return np.allclose(m.conj().T @ m, np.eye(len(m)))
th, ph, la = 0.7, 1.3, -0.4
chk = {
 "all gates unitary (random angles)": all(unitary(g) for g in [H,X,Y,Z,S,T,Rx(th),Ry(th),Rz(th),P(ph),U3(th,ph,la)]),
 "HZH==X": np.allclose(H@Z@H, X), "HXH==Z": np.allclose(H@X@H, Z),
 "Rz(pi)==-iZ": np.allclose(Rz(np.pi), -1j*Z), "Rx(pi)==-iX": np.allclose(Rx(np.pi), -1j*X),
 "Ry(pi)==-iY": np.allclose(Ry(np.pi), -1j*Y), "SS==Z": np.allclose(S@S, Z), "TT==S": np.allclose(T@T, S),
 "P==e^{i phi/2}Rz": np.allclose(P(ph), np.exp(1j*ph/2)*Rz(ph)),
 "U3(t,-pi/2,pi/2)==Rx": np.allclose(U3(th,-np.pi/2,np.pi/2), Rx(th)), "U3(t,0,0)==Ry": np.allclose(U3(th,0,0), Ry(th)),
 "CNOT": np.array_equal(cnot(1,2,2).toarray().real, np.array([[1,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]])),
 "SWAP": np.array_equal(swap(1,2,2).toarray().real, np.array([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]])),
 "Bell": np.allclose(cnot(1,2,2)@embed(H,1,2)@np.array([1,0,0,0]), np.array([1,0,0,1])/np.sqrt(2)),
 "X on qubit1 of 3 -> |100>": np.argmax(embed(X,1,3)@np.eye(8)[0]) == 4,
}
u = rng_np.normal(size=16)+1j*rng_np.normal(size=16); u /= np.linalg.norm(u)
chk["|QFT u - Fourier[u]| (Fourier = sqrt(M) ifft)"] = float(np.max(np.abs(qft_matrix(4)@u - np.sqrt(16)*np.fft.ifft(u))))
chk["|QFT^dag u - InverseFourier[u]|"] = float(np.max(np.abs(qft_matrix(4).conj().T@u - np.fft.fft(u)/4)))
chk["|gate-level QFT - QFT matrix| m=4"] = float(np.max(np.abs(circuit_matrix(qft_gates(4,4)).toarray() - qft_matrix(4))))
chk["QFT unitary m=1..6"] = all(unitary(qft_matrix(m)) for m in range(1,7))
prod = controlled_modmul(7,15,8,4,0)
for j in range(1,8): prod = controlled_modmul(7,15,8,4,j) @ prod
chk["prod controlled-U^(2^j) == modexp perm"] = (abs(prod - modexp_perm(7,15,8,4)).max() == 0)
chk["modexp perm is permutation"] = bool((modexp_perm(7,15,8,4).sum(axis=0) == 1).all() and (modexp_perm(7,15,8,4).sum(axis=1) == 1).all())
pm, pf = order_finding_matrix(7,15), order_finding_fast(7,15)
chk["Matrix vs Fast engine, N=15 a=7"] = float(np.max(np.abs(pm-pf)))
chk["Matrix (gate-level modexp) vs Fast, N=15"] = float(np.max(np.abs(order_finding_matrix(7,15,"Gates")-pf)))
chk["Matrix vs Fast, N=21 a=2"] = float(np.max(np.abs(order_finding_matrix(2,21)-order_finding_fast(2,21))))
chk["N=15 a=7 peaks (x: P)"] = {int(x): round(float(pf[x]),6) for x in np.nonzero(pf>1e-9)[0]}
chk["Convergents(3/8) like Mathematica"] = [str(c) for c in convergents(Fraction(3,8))]
out["checks"] = chk

def table(N, shots=2000):
    rows = []
    for a in range(2, N):
        if math.gcd(a, N) != 1: continue
        r = mult_order(a, N); pr = probs_for(a, N)
        usable = (r % 2 == 0 and pow(a, r//2, N) != N-1)
        rows.append({"a": a, "r": r, "usable": usable, "sampled": per_shot_success(a, N, shots, probs=pr),
                     "exact": round(exact_success(a, N, pr), 4)})
    return rows
out["N15"] = {"shor": shor_factor(15, rng, verbose=True), "table": table(15)}
out["N21"] = {"shor": shor_factor(21, rng), "table": table(21, 1000)}
out["N30"] = {"shor": shor_factor(30, rng), "complete": factor_completely(30, rng)}
p30 = probs_for(7, 30)
out["N30"]["forced_a7"] = {"r": mult_order(7,30), "qubits": 3*nwork(30),
   "sampled": per_shot_success(7, 30, 2000, probs=p30), "exact": round(exact_success(7,30,p30),4),
   "factors_from_r4": factors_from_period(7,4,30),
   "peaks": {int(x): round(float(p30[x]),4) for x in np.nonzero(p30>1e-9)[0]}}
out["N30"]["forced_table"] = [{"a": a, "r": mult_order(a,30), "res": factors_from_period(a, mult_order(a,30), 30)}
                              for a in range(2,30) if math.gcd(a,30)==1]
out["N35"] = {"shor": shor_factor(35, rng)}
# how many quantum runs does the full driver need? (random a, 200 repetitions)
for N in (15, 21, 35):
    runs, lucky = [], 0
    for _ in range(200):
        r = shor_factor(N, rng)
        if r["method"] == "lucky gcd": lucky += 1
        runs.append(sum(1 for t in r["tries"] if "x" in t))
    out[f"driver_stats_N{N}"] = {"lucky_gcd_frac": lucky/200, "mean_quantum_runs": float(np.mean(runs)),
                                 "max_quantum_runs": int(max(runs))}
json.dump(out, open("results.json","w"), indent=1, default=str)
print(json.dumps(out, indent=1, default=str))
