import sys, time, resource
from shor_reference import *
N, a, eng = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
base = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
t = time.perf_counter(); p = probs_for(a, N, eng); t = time.perf_counter() - t
peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
w = nwork(N); m = 2*w
reps = 10000; t0 = time.perf_counter()
for _ in range(reps): trial_division(N)
td = (time.perf_counter() - t0)/reps
r = mult_order(a, N)
print(json.dumps({"N": N, "a": a, "r": r, "qubits": m+w, "engine": eng, "sim_s": round(t, 3),
  "state_MB": 16*2**(m+w)/2**20, "peak_rss_MB": round(peak/1024, 1), "baseline_rss_MB": round(base/1024, 1),
  "trial_div_us": round(td*1e6, 3), "exact_success": round(exact_success(a, N, p), 4)}))
