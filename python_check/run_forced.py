from shor_reference import *
import shor_reference as R
rng = random.Random(7)
class Fixed:
    def __init__(s, a): s.a = a
    def randint(s, lo, hi): return s.a
for N, a in [(15, 7), (21, 2), (35, 2)]:
    print(N, a, json.dumps(shor_factor(N, Fixed(a), max_tries=10)))
# noise stretch goal, N=15 a=7
def noisy(a, N, sigma, draws=50):
    w = nwork(N); m = 2*w; M = 2**m; W = 2**w
    bits = np.array([[(x >> (m-1-k)) & 1 for k in range(m)] for x in range(M)])
    ok = np.array([factors_from_period(a, period_from_measurement(x, m, a, N), N)[0] == "OK" for x in range(M)])
    s = 0
    for _ in range(draws):
        eps = rng_np.normal(0, sigma, m)
        amp = np.zeros((M, W), complex)
        amp[np.arange(M), [pow(a, x, N) for x in range(M)]] = np.exp(1j*bits@eps)/np.sqrt(M)
        p = (np.abs(np.fft.fft(amp, axis=0)/np.sqrt(M))**2).sum(1)
        s += p[ok].sum()
    return s/draws
print("noise N=15 a=7:", {s: round(noisy(7, 15, s), 3) for s in [0, 0.1, 0.3, 0.5, 1.0, 2.0]})
print("noise N=21 a=2:", {s: round(noisy(2, 21, s), 3) for s in [0, 0.1, 0.3, 0.5, 1.0]})
