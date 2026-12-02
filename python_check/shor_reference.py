"""Python/NumPy mirror of shor.wl, used to test the algorithm (no Mathematica on the box).
Same conventions: qubit 1 = most significant bit; index(x, y) = x*2^w + y; m = 2w counting qubits.
Mathematica's Fourier[u] (FourierParameters {0,1}) == sqrt(M)*np.fft.ifft(u)."""
import numpy as np, scipy.sparse as sp, math, random, sys, time, json, resource
from fractions import Fraction

# ---------- 1. gates ----------
H = np.array([[1, 1], [1, -1]]) / np.sqrt(2); X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1, -1]).astype(complex)
S = np.diag([1, 1j]); T = np.diag([1, np.exp(1j*np.pi/4)]); I2 = np.eye(2)
Rx = lambda t: np.array([[np.cos(t/2), -1j*np.sin(t/2)], [-1j*np.sin(t/2), np.cos(t/2)]])
Ry = lambda t: np.array([[np.cos(t/2), -np.sin(t/2)], [np.sin(t/2), np.cos(t/2)]])
Rz = lambda t: np.diag([np.exp(-1j*t/2), np.exp(1j*t/2)])
P = lambda p: np.diag([1, np.exp(1j*p)])
U3 = lambda t, p, l: np.array([[np.cos(t/2), -np.exp(1j*l)*np.sin(t/2)],
                               [np.exp(1j*p)*np.sin(t/2), np.exp(1j*(p+l))*np.cos(t/2)]])
P0 = np.diag([1, 0]); P1 = np.diag([0, 1])

def on_qubits(ops, n):
    out = sp.csr_matrix(ops.get(1, I2))
    for k in range(2, n+1):
        out = sp.kron(out, sp.csr_matrix(ops.get(k, I2)), format='csr')
    return out
embed = lambda g, k, n: on_qubits({k: g}, n)
controlled = lambda u, c, t, n: on_qubits({c: P0}, n) + on_qubits({c: P1, t: u}, n)
cnot = lambda c, t, n: controlled(X, c, t, n)
cphase = lambda p, c, t, n: controlled(P(p), c, t, n)
swap = lambda i, j, n: cnot(i, j, n) @ cnot(j, i, n) @ cnot(i, j, n)

# ---------- 3. QFT ----------
def qft_matrix(m):
    M = 2**m; j = np.arange(M)
    return np.exp(2j*np.pi*np.outer(j, j)/M)/np.sqrt(M)
def qft_gates(m, nq):
    g = []
    for j in range(1, m+1):
        g.append(embed(H, j, nq))
        for k in range(j+1, m+1):
            g.append(cphase(2*np.pi/2**(k-j+1), k, j, nq))
    for j in range(1, m//2+1):
        g.append(swap(j, m+1-j, nq))
    return g
inverse_qft_gates = lambda m, nq: [x.conj().T.tocsr() for x in reversed(qft_gates(m, nq))]
def qft_specs(m):
    sp_ = []
    for j in range(1, m+1):
        sp_.append(("H", j)); sp_ += [("CP", 2*np.pi/2**(k-j+1), k, j) for k in range(j+1, m+1)]
    return sp_ + [("SWAP", j, m+1-j) for j in range(1, m//2+1)]
def spec_to_gate(s, nq):
    if s[0] == "H": return embed(H, s[1], nq)
    if s[0] == "CP": return cphase(s[1], s[2], s[3], nq)
    return swap(s[1], s[2], nq)
def inverse_qft_gate_stream(m, nq):
    for s in reversed(qft_specs(m)): yield spec_to_gate(s, nq).conj().T.tocsr()
def circuit_matrix(gates):
    out = gates[0]
    for g in gates[1:]: out = g @ out
    return out

# ---------- 5. Shor ----------
nwork = lambda N: math.ceil(math.log2(N))
def modexp_perm(a, N, m, w):
    W = 2**w; rows = []; cols = []
    for x in range(2**m):
        ax = pow(a, x, N)
        for y in range(W):
            rows.append(x*W + ((y*ax) % N if y < N else y)); cols.append(x*W + y)
    D = 2**(m+w)
    return sp.csr_matrix((np.ones(D), (rows, cols)), shape=(D, D))
def controlled_modmul(a, N, m, w, j):
    W = 2**w; c = pow(a, 2**j, N); rows = []; cols = []
    for x in range(2**m):
        on = (x >> j) & 1
        for y in range(W):
            rows.append(x*W + ((c*y) % N if (on and y < N) else y)); cols.append(x*W + y)
    D = 2**(m+w)
    return sp.csr_matrix((np.ones(D), (rows, cols)), shape=(D, D))

def counting_probs(psi, w):
    return (np.abs(psi.reshape(-1, 2**w))**2).sum(axis=1)

def order_finding_matrix(a, N, modexp="Single"):
    w = nwork(N); m = 2*w; nq = m + w
    psi = np.zeros(2**nq, complex); psi[1] = 1.0        # |0..0>|0..01>
    for k in range(1, m+1): psi = embed(H, k, nq) @ psi
    if modexp == "Gates":
        for j in range(m): psi = controlled_modmul(a, N, m, w, j) @ psi
    else:
        psi = modexp_perm(a, N, m, w) @ psi
    for g in inverse_qft_gate_stream(m, nq): psi = g @ psi    # one gate in memory at a time
    return counting_probs(psi, w)

def order_finding_fast(a, N):
    w = nwork(N); m = 2*w; M = 2**m; W = 2**w
    amp = np.zeros((M, W), complex); amp[:, 1] = 1/np.sqrt(M)
    new = np.zeros_like(amp); yy = np.arange(W)
    for x in range(M):                       # permute the y index of each row
        ax = pow(a, x, N)
        perm = np.where(yy < N, (yy*ax) % N, yy)
        new[x, perm] = amp[x]
    del amp
    new = np.fft.fft(new, axis=0) / np.sqrt(M)   # == InverseFourier down each column == QFT^dagger
    return (np.abs(new)**2).sum(axis=1)

def probs_for(a, N, engine="Fast"):
    return order_finding_matrix(a, N) if engine == "Matrix" else order_finding_fast(a, N)

def convergents(fr):
    """same list as Mathematica Convergents[p/q]"""
    p, q = fr.numerator, fr.denominator; cf = []
    while q:
        a0 = p // q; cf.append(a0); p, q = q, p - a0*q
    out = []; h0, h1, k0, k1 = 1, cf[0], 0, 1
    out.append(Fraction(h1, k1))
    for ai in cf[1:]:
        h0, h1 = h1, ai*h1 + h0; k0, k1 = k1, ai*k1 + k0; out.append(Fraction(h1, k1))
    return out

def period_from_measurement(x, m, a, N):
    dens = []
    for c in convergents(Fraction(x, 2**m)):
        if c.denominator not in dens: dens.append(c.denominator)
    for d in dens:
        if d < N and pow(a, d, N) == 1: return d
    return None

def factors_from_period(a, r, N):
    if r is None: return ("Fail", "no period from this x")
    if r % 2: return ("Fail", "odd r")
    h = pow(a, r//2, N)
    if h == N - 1: return ("Fail", "a^(r/2) = -1 mod N")
    f = sorted({g for g in (math.gcd(h-1, N), math.gcd(h+1, N)) if 1 < g < N})
    return ("OK", f) if f else ("Fail", "trivial gcd")

def mult_order(a, N):
    r, v = 1, a % N
    while v != 1: v = v*a % N; r += 1
    return r

def is_prime(n): return n > 1 and all(n % d for d in range(2, int(n**0.5)+1))

def shor_factor(N, rng, engine="Fast", max_tries=20, verbose=False):
    if is_prime(N): return {"N": N, "factors": [N], "method": "prime"}
    if N % 2 == 0: return {"N": N, "factors": [2, N//2], "method": "classical preprocessing: N even"}
    for k in range(int(math.log2(N)), 1, -1):
        b = round(N**(1/k))
        if b**k == N: return {"N": N, "factors": [b, N//b], "method": "perfect power"}
    w = nwork(N); m = 2*w; log = []
    for t in range(1, max_tries+1):
        a = rng.randint(2, N-1); g = math.gcd(a, N)
        if g > 1:
            log.append({"try": t, "a": a, "result": f"lucky gcd {g}"})
            return {"N": N, "factors": sorted([g, N//g]), "method": "lucky gcd", "tries": log}
        probs = probs_for(a, N, engine)
        x = int(rng_np.choice(len(probs), p=probs/probs.sum()))
        r = period_from_measurement(x, m, a, N)
        res = factors_from_period(a, r, N)
        log.append({"try": t, "a": a, "x": x, "x/M": str(Fraction(x, 2**m)), "r": r, "result": res[1]})
        if res[0] == "OK":
            f = res[1][0]
            return {"N": N, "factors": sorted([f, N//f]), "method": "quantum order finding",
                    "qubits": m+w, "tries": log}
    return {"N": N, "factors": None, "tries": log}

def factor_completely(N, rng, **kw):
    if N == 1: return []
    if is_prime(N): return [N]
    res = shor_factor(N, rng, **kw)
    return sorted(sum((factor_completely(f, rng, **kw) for f in res["factors"]), []))

def per_shot_success(a, N, shots=2000, engine="Fast", probs=None):
    w = nwork(N); m = 2*w
    if probs is None: probs = probs_for(a, N, engine)
    xs = rng_np.choice(len(probs), size=shots, p=probs/probs.sum())
    ok = sum(factors_from_period(a, period_from_measurement(int(x), m, a, N), N)[0] == "OK" for x in xs)
    return ok/shots

def exact_success(a, N, probs):
    w = nwork(N); m = 2*w
    return float(sum(p for x, p in enumerate(probs)
                     if factors_from_period(a, period_from_measurement(x, m, a, N), N)[0] == "OK"))

def trial_division(N):
    d = 2
    while N % d: d += 1
    return d

rng_np = np.random.default_rng(2026)
