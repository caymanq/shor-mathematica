import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Arc
from shor_reference import *
BLUE = (0.74, 0.86, 0.97)

def draw_circuit(wire_labels, moments, braces=(), fname="c.png", dx=1.35, bw=0.95, fs=13, width=11):
    nq = len(wire_labels); nc = len(moments); xend = (nc + 0.7)*dx
    wend = [xend]*nq
    fig, ax = plt.subplots(figsize=(width, 0.55*nq + 0.6))
    later = []
    for c, mom in enumerate(moments, 1):
        x = c*dx
        for op in mom:
            if op[0] in ("Gate", "CGate"):
                if op[0] == "Gate": lab, tg, w = op[1], op[2], (op[3] if len(op) > 3 else bw); ctrl = []
                else: lab, ctrl, tg, w = op[1], op[2], op[3], (op[4] if len(op) > 4 else bw)
                lo, hi = min(tg), max(tg)
                if ctrl:
                    qs = list(ctrl) + list(tg); ax.plot([x, x], [-min(qs), -max(qs)], 'k', lw=1.2, zorder=2)
                    for q in ctrl: ax.add_patch(plt.Circle((x, -q), 0.1, color='k', zorder=5))
                ax.add_patch(Rectangle((x - w/2, -hi - 0.33), w, hi - lo + 0.66, fc=BLUE, ec='k', zorder=3))
                ax.text(x, -(lo + hi)/2, lab, ha='center', va='center', fontsize=fs, zorder=6)
            elif op[0] == "Measure":
                q = op[1]; wend[q-1] = x
                ax.add_patch(Rectangle((x - 0.33, -q - 0.33), 0.66, 0.66, fc='k', ec='k', zorder=3))
                ax.add_patch(Arc((x, -q - 0.15), 0.44, 0.44, theta1=0, theta2=180, color='w', lw=1.5, zorder=4))
                ax.plot([x, x + 0.17], [-q - 0.15, -q + 0.2], 'w', lw=1.5, zorder=4)
    for q in range(1, nq+1):
        ax.plot([0.35, wend[q-1]], [-q, -q], 'k', lw=1.2, zorder=1)
        if wire_labels[q-1]: ax.text(0.3, -q, wire_labels[q-1], ha='right', va='center', fontsize=fs)
    for lo, hi, lab in braces:
        bx = -0.45
        ax.plot([bx+0.15, bx, bx, bx+0.15], [-lo+0.3, -lo+0.3, -hi-0.3, -hi-0.3], 'k', lw=1.2)
        ax.text(bx - 0.12, -(lo+hi)/2, lab, ha='right', va='center', fontsize=fs)
    ax.set_xlim(-2.6, xend + 0.3); ax.set_ylim(-nq - 0.7, -0.3); ax.set_aspect('equal'); ax.axis('off')
    fig.savefig(fname, dpi=150, bbox_inches='tight'); plt.close(fig)

def textbook(m=4, nwork=3):
    work = list(range(m+1, m+nwork+1))
    lab = lambda j: "$U$" if j == 0 else ("$U^{2}$" if j == 1 else ("$U^{2^{m-1}}$" if j == m-1 else f"$U^{{2^{j}}}$"))
    mom = [[("Gate", "H", [q]) for q in range(1, m+1)]]
    mom += [[("CGate", lab(j-1), [j], work, 1.2)] for j in range(1, m+1)]
    mom += [[("Gate", r"QFT$^\dagger_{2^m}$", list(range(1, m+1)), 1.35)]]
    mom += [[("Measure", q) for q in range(1, m+1)]]
    draw_circuit([r"$|0\rangle$"]*m + [None]*nwork, mom,
                 braces=[(1, m, r"$|0\rangle^{\otimes m}$"), (m+1, m+nwork, r"$|\psi\rangle$")],
                 fname="../qpe_circuit_textbook_python.png")

def shor_diagram(a, N):
    w = nwork(N); m = 2*w; work = list(range(m+1, m+w+1))
    mom = [[("Gate", "H", [q]) for q in range(1, m+1)]]
    mom += [[("CGate", f"$U^{{2^{j}}}$\n" + r"$\times$" + f"{pow(a, 2**j, N)}", [m-j], work, 1.1)] for j in range(m)]
    mom += [[("Gate", r"QFT$^\dagger_{" + str(2**m) + "}$", list(range(1, m+1)), 1.35)]]
    mom += [[("Measure", q) for q in range(1, m+1)]]
    draw_circuit([r"$|0\rangle$"]*m + [None]*w, mom,
                 braces=[(1, m, r"$|0\rangle^{\otimes " + str(m) + "}$"), (m+1, m+w, r"$|1\rangle$")],
                 fname=f"../shor{N}_circuit_python.png", width=15, fs=12)

def histogram(a, N, shots=4000):
    w = nwork(N); m = 2*w; M = 2**m; r = mult_order(a, N)
    p = probs_for(a, N); xs = rng_np.choice(M, size=shots, p=p/p.sum())
    fig, axs = plt.subplots(2, 1, figsize=(9, 6.5))
    for k in range(r): [ax.axvline(k*M/r, color='r', ls='--', lw=0.7, zorder=0) for ax in axs]
    axs[0].vlines(np.arange(M), 0, p, color='C0', lw=1.2); axs[0].set_ylabel("P(x)")
    axs[0].set_title(f"Exact P(x), N={N}, a={a}, r={r}   (red: x = k·2^{m}/r)")
    bins = max(1, M//256)
    axs[1].hist(xs, bins=np.arange(-0.5, M + bins, bins), color='C2'); axs[1].set_ylabel("counts")
    axs[1].set_xlabel("counting register x"); axs[1].set_title(f"{shots} sampled shots")
    for ax in axs: ax.set_xlim(-M*0.01, M*1.01)
    fig.tight_layout(); fig.savefig(f"../hist_N{N}_a{a}_python.png", dpi=130); plt.close(fig)

textbook(); shor_diagram(7, 15)
for a, N in [(7, 15), (2, 21), (7, 30), (2, 35)]: histogram(a, N)
print("ok")
