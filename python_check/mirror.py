"""Faithful Python mirror of the FIXED shor.nb (Cayman Quinn's notebook).
Each function mirrors the Mathematica definition of the same name.
Conventions mirrored exactly:
  * big-endian registers, state index = x*2^n + y  (KroneckerProduct[counting, work])
  * QFTGate[m]_{k,x} = e^{+2 pi i k x/Q}/sqrt(Q);  InverseQFTGate = ConjugateTranspose
  * Mathematica InverseFourier[u]_s = (1/sqrt Q) sum_r u_r e^{-2 pi i r s/Q} = numpy.fft.fft(u)/sqrt(Q)
"""
import math, random
from fractions import Fraction
import numpy as np
import scipy.sparse as sp
from sympy import isprime, n_order

MAX_QUBITS = 24  # $ShorMaxQubits

def ceil_log2(x):            # Ceiling[Log2[x]] for integer x >= 1
    return (x - 1).bit_length()

def RegisterSizes(num):      # {Ceiling[Log2[num^2]], Ceiling[Log2[num]]}
    assert num > 1
    return ceil_log2(num * num), ceil_log2(num)

# ---------- gates ----------
P0 = np.array([[1, 0], [0, 0]]); P1 = np.array([[0, 0], [0, 1]])

def QFTGate(m):
    q = 2 ** m
    k = np.arange(q)
    return np.exp(2j * np.pi * np.outer(k, k) / q) / math.sqrt(q)

def InverseQFTGate(m):
    return QFTGate(m).conj().T

def ModularMultiplicationGate(a, num, n):
    dim = 2 ** n
    if num < 2 or dim < num or math.gcd(a, num) != 1:
        return None
    image = [(a * y) % num if y < num else y for y in range(dim)]
    return sp.csr_matrix((np.ones(dim), (image, list(range(dim)))), shape=(dim, dim))

def ModularExponentiationGate(a, num, m, n):
    if ModularMultiplicationGate(a, num, n) is None:
        return None
    ident = lambda d: sp.identity(d, format="csr")
    def controlledPower(j):
        U = ModularMultiplicationGate(pow(a, 2 ** (m - j), num), num, n)
        t0 = sp.kron(sp.kron(sp.kron(ident(2 ** (j - 1)), P0), ident(2 ** (m - j))), ident(2 ** n))
        t1 = sp.kron(sp.kron(sp.kron(ident(2 ** (j - 1)), P1), ident(2 ** (m - j))), U)
        return (t0 + t1).tocsr()
    G = controlledPower(1)
    for j in range(2, m + 1):
        G = G @ controlledPower(j)
    return G

def PrepareModularRegister(m, n):
    psi = np.zeros(2 ** (m + n)); psi[1::2 ** n] = 1 / math.sqrt(2 ** m)   # uniform (x) |1>
    return psi

def ModularExponentiationRegister(a, num, m, n):
    u = ModularExponentiationGate(a, num, m, n)
    return None if u is None else u @ PrepareModularRegister(m, n)

def ApplyRegisterInverseQFT(psi, m, n):
    amps = psi.reshape(2 ** m, 2 ** n)
    return (InverseQFTGate(m) @ amps).reshape(-1)

def CountingRegisterProbabilities(psi, m, n):
    return (np.abs(psi.reshape(2 ** m, 2 ** n)) ** 2).sum(axis=1)

# ---------- classical post-processing (mirrors cell 11/12) ----------
def Convergents(fr):          # Mathematica Convergents[rational]
    p, q = fr.numerator, fr.denominator
    cf = []
    while q:
        a = p // q; cf.append(a); p, q = q, p - a * q
    out = []; h0, h1, k0, k1 = 0, 1, 1, 0
    for a in cf:
        h0, h1 = h1, a * h1 + h0; k0, k1 = k1, a * k1 + k0
        out.append(Fraction(h1, k1))
    return out

def PeriodCandidates(k, m, num):
    q = 2 ** m
    if k <= 0 or k >= q: return []
    cands = [c.denominator for c in Convergents(Fraction(k, q))]
    out = []
    for c in cands:
        if 1 < c < num and c not in out: out.append(c)
    return out

def ValidPeriodQ(a, num, r): return r > 0 and pow(a, r, num) == 1

def FactorInteger_primes(r):
    ps, d = [], 2
    while d * d <= r:
        if r % d == 0:
            ps.append(d)
            while r % d == 0: r //= d
        d += 1
    if r > 1: ps.append(r)
    return ps

def ReducePeriod(a, num, r):
    if not ValidPeriodQ(a, num, r): return None
    period = r
    for p in FactorInteger_primes(r):
        while period % p == 0 and pow(a, period // p, num) == 1:
            period //= p
    return period

def RecoverPeriodMultiple(measurements, m, a, num):
    cands = [1]
    for k in measurements:
        new = PeriodCandidates(k, m, num)
        allc = cands + new + [math.lcm(c, d) for c in cands for d in new]
        seen = []
        for c in allc:
            if c not in seen: seen.append(c)
        cands = [c for c in seen if c < num]
    valid = [c for c in cands if ValidPeriodQ(a, num, c)]
    if not valid: return None
    return ReducePeriod(a, num, min(valid))

def EuclideanGCD(a, b):
    while b != 0: a, b = b, a % b
    return abs(a)

def FactorsFromPeriod(a, num, r):
    if not (1 < a < num) or r <= 0 or EuclideanGCD(a, num) != 1: return None
    if pow(a, r, num) != 1 or r % 2: return None
    x = pow(a, r // 2, num)
    if x == 1 or x == num - 1: return None
    p = EuclideanGCD(x - 1, num); q = EuclideanGCD(x + 1, num)
    return sorted([p, q]) if (1 < p < num and 1 < q < num) else None

def ClassicalPreprocessing(num):
    if num < 2: return None
    if isprime(num): return [num]
    if num % 2 == 0: return sorted([2, num // 2])
    for k in range(num.bit_length() - 1, 1, -1):
        b = round(num ** (1 / k))
        for bb in (b - 1, b, b + 1):
            if bb > 1 and bb ** k == num:
                return sorted([bb, num // bb])
    return None

# ---------- fast quantum period finding (mirrors QuantumPeriodFindingFast) ----------
def counting_probabilities_fast(a, num, m):
    q = 2 ** m
    values = np.array([pow(a, x, num) for x in range(q)])
    probs = np.zeros(q)
    for y in np.unique(values):
        col = (values == y).astype(float) / math.sqrt(q)
        probs += np.abs(np.fft.fft(col) / math.sqrt(q)) ** 2   # InverseFourier
    return probs

def QuantumPeriodFindingFast(a, num, maxShots, rng, info=None):
    m, n = RegisterSizes(num)
    if m + n > MAX_QUBITS:
        m = MAX_QUBITS - n
    if m < n:
        return None
    probs = counting_probabilities_fast(a, num, m)
    shots = rng.choices(range(2 ** m), weights=probs, k=maxShots)
    if info is not None: info.update(m=m, n=n, shots=shots)
    return RecoverPeriodMultiple(shots, m, a, num)

def ShorAlgorithm(num, rng, maxAttempts=10, maxShots=20, log=None):
    if not isinstance(num, int) or isinstance(num, bool): return "INVALID"
    if num < 2 or maxAttempts < 1 or maxShots < 1: return "INVALID"
    cf = ClassicalPreprocessing(num)
    if cf is not None:
        if log is not None: log.append(("classical", cf))
        return cf
    attempted = []
    for attempt in range(1, maxAttempts + 1):          # result = Catch[Do[...]]
        avail = sorted(set(range(2, num)) - set(attempted))
        if not avail: break
        a = rng.choice(avail); attempted.append(a)
        d = EuclideanGCD(a, num)
        if 1 < d < num:
            if log is not None: log.append(("gcd", a, d))
            return sorted([d, num // d])               # Throw
        r = QuantumPeriodFindingFast(a, num, maxShots, rng)
        if r is None or pow(a, r, num) != 1 or r % 2: 
            if log is not None: log.append(("retry", a, r)); 
            continue
        x = pow(a, r // 2, num)
        if x == 1 or x == num - 1:
            if log is not None: log.append(("trivial", a, r)); 
            continue
        p = EuclideanGCD(x - 1, num); q = EuclideanGCD(x + 1, num)
        d = p if 1 < p < num else (q if 1 < q < num else None)
        if d is not None:
            if log is not None: log.append(("quantum", a, r, d))
            return sorted([d, num // d])               # Throw
    return None

def ShorFactorComplete(num, rng):
    if not isinstance(num, int): return "INVALID"
    if num < 2: return []
    split = ShorAlgorithm(num, rng, 10, 20)
    if split is None: return None
    if len(split) == 1: return split
    parts = [ShorFactorComplete(s, rng) for s in split]
    if any(p is None for p in parts): return None
    return sorted(x for p in parts for x in p)
