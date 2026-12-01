"""Figures and peak tables for docs/report-casimir (parameter-free Casimir-projected closure, H4/STO-3G, kT = 0.5).
Protocol as tools/visible_report.py: Hann window, 8x zero padding, one-sided amplitude; cosine over 0.1-1.5 Ha."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, os
def spectrum(t, x): w = np.hanning(len(x)); return 2 * np.pi * np.fft.rfftfreq(8 * len(x), t[1] - t[0]), np.abs(np.fft.rfft((x - x.mean()) * w, 8 * len(x))) * 2 / w.sum()
def peaks(om, a, k=6):
    i = np.where((a[1:-1] > a[:-2]) & (a[1:-1] > a[2:]) & (om[1:-1] > 0.1) & (om[1:-1] < 1.5))[0] + 1; i = i[np.argsort(-a[i])][:k]; return [(om[j], a[j]) for j in i]
def cosine(om, a, b): k = (om > 0.1) & (om < 1.5); return a[k] @ b[k] / np.linalg.norm(a[k]) / np.linalg.norm(b[k])
def rms(e, t, a, b): k = (t >= a) & (t <= b); return np.sqrt(np.mean(e[k] ** 2))
runs = {k: np.load("results/casimir_closure_pt2_model_k%s.npz" % k) for k in ("0.30", "0.05")}
base = {k: np.load("results/visible_prop_Gibbs_%s.npz" % k) for k in ("exact", "F0P", "rank3")}
fig, ax = plt.subplots(3, 2, figsize=(11, 9))
for c, (kk, z) in enumerate(runs.items()):
    t, mu, ex = z["t"], z["mu"], z["exact"]; om, a1 = spectrum(t, mu); _, a0 = spectrum(t, ex)
    print("== kick %s: mean dipole model %.4f exact %.4f; cosine %.3f" % (kk, mu.mean(), ex.mean(), cosine(om, a0, a1)))
    e = mu - ex; e0 = (mu - mu.mean()) - (ex - ex.mean())
    print("   rms error raw    ", " ".join("%.4f" % rms(e, t, *w) for w in ((0, 5), (0, 25), (25, 50), (50, 100), (100, 200))))
    print("   rms error, means removed", " ".join("%.4f" % rms(e0, t, *w) for w in ((0, 5), (0, 25), (25, 50), (50, 100), (100, 200))), " exact rms %.4f model rms %.4f" % ((ex - ex.mean()).std(), (mu - mu.mean()).std()))
    print("   exact peaks ", " ".join("%.3f(%.4f)" % p for p in peaks(om, a0))); print("   model peaks ", " ".join("%.3f(%.4f)" % p for p in peaks(om, a1)))
    for r_, (lo, hi) in enumerate(((0, 50), (100, 200))):
        k = (t >= lo) & (t <= hi); ax[r_, c].plot(t[k], ex[k], "k", lw=1.2, label="exact (kicked exact Gibbs state)"); ax[r_, c].plot(t[k], mu[k], "C3", lw=1, label="rung 2 entropy-projected closure: propagates $\\gamma_1,\\gamma_2$, slaved $\\lambda_3$ (est. $M^7$)")
        ax[r_, c].set_xlabel("t (a.u.)"); ax[r_, c].set_ylabel(r"$\langle\mu_x\rangle$ (a.u.)"); ax[r_, c].set_title("kick %s, %d-%d a.u." % (kk, lo, hi))
    ax[0, c].legend(fontsize=8); k = (om > 0.1) & (om < 1.5); ax[2, c].plot(om[k], a0[k], "k", lw=1.2); ax[2, c].plot(om[k], a1[k], "C3", lw=1.2, label="rung 2 entropy-projected closure"); ax[2, c].set_xlabel("frequency (Ha)"); ax[2, c].set_ylabel("amplitude (a.u.)"); ax[2, c].set_title("amplitude spectrum, 200 a.u. Hann window")
    if kk == "0.30":
        for nm, col in (("F0P", "C0"), ("rank3", "C2")):
            o2, a2 = spectrum(base[nm]["t_s"], base[nm]["mu"]); ax[2, c].plot(o2[k], a2[k], col, lw=0.8, alpha=0.8, label={"F0P": "rank 2, F0+P closure", "rank3": "rank 3, $\\lambda_4=0$"}[nm]); print("   %s cosine %.3f peaks" % (nm, cosine(om, a0, a2)), " ".join("%.3f(%.4f)" % p for p in peaks(o2, a2)))
            eb = base[nm]["mu"] - base["exact"]["mu"]; print("      rms error", " ".join("%.4f" % rms(eb, base[nm]["t_s"], *w) for w in ((0, 5), (0, 25), (25, 50), (50, 100), (100, 200))))
        print("   baseline exact vs this exact: max diff %.2e" % np.abs(base["exact"]["mu"] - ex).max())
ax[2, 0].plot([], [], "k", label="exact"); ax[2, 0].legend(fontsize=7); fig.suptitle("H$_4$/STO-3G, kT = 0.5 Ha. Red = rung 2 of the hierarchy (state variables $\\gamma_1,\\gamma_2$; $\\lambda_3$ from the entropy condition; parameter-free second-order entropy)", fontsize=9); plt.tight_layout(); plt.savefig("docs/report-casimir/dipole.png", dpi=140)
f = "results/casimir_closure_pt2_model_k0.30_T40.npz"
if os.path.exists(f):
    z = np.load(f); m = z["mins"]; xm = z["ex_mins"]; tm = 0.5 * np.arange(len(m)); fig, ax = plt.subplots(1, 3, figsize=(11, 3))
    for j, nm in enumerate("DQG"):
        ax[j].plot(tm, m[:, j], "C3", label="rung 2 entropy-projected closure"); ax[j].plot(0.5 * np.arange(len(xm)), xm[:, j], "k", label="exact"); ax[j].axhline(0, color="gray", lw=0.5); ax[j].set_title("smallest eigenvalue of %s" % nm); ax[j].set_xlabel("t (a.u.)")
    ax[0].legend(fontsize=8); plt.tight_layout(); plt.savefig("docs/report-casimir/mins.png", dpi=140)
    print("min-eig trace D: first negative t = %s; min %.3e at t = %.1f; fraction of samples negative %.3f" % (tm[m[:, 0] < 0][:1], m[:, 0].min(), tm[m[:, 0].argmin()], (m[:, 0] < 0).mean()))
