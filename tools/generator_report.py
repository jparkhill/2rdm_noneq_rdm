"""Figures and tables for docs/report-generator: generator (K) propagation on H4/STO-3G, grand canonical, kick 0.3, 200 a.u.
G = Gaussian-reference projector (tensor code tools/dual_tensor.py); KM = exact Kubo-Mori projector (Fock space, tools/dual_fock.py).
Spectra: Hann window, 8x zero padding, cosine over 0.1-1.5 Ha (protocol of tools/casimir_report.py)."""
import numpy as np, matplotlib, os; matplotlib.use("Agg"); import matplotlib.pyplot as plt
def spectrum(t, x): w = np.hanning(len(x)); return 2 * np.pi * np.fft.rfftfreq(8 * len(x), t[1] - t[0]), np.abs(np.fft.rfft((x - x.mean()) * w, 8 * len(x))) * 2 / w.sum()
def cosine(om, a, b): k = (om > 0.1) & (om < 1.5); return a[k] @ b[k] / np.linalg.norm(a[k]) / np.linalg.norm(b[k])
def peaks(om, a, k=4):
    i = np.where((a[1:-1] > a[:-2]) & (a[1:-1] > a[2:]) & (om[1:-1] > 0.1) & (om[1:-1] < 1.5))[0] + 1; i = i[np.argsort(-a[i])][:k]; return " ".join("%.3f(%.3f)" % (om[j], a[j]) for j in i)
rms = lambda e, t, a, b: np.sqrt(np.mean(e[(t >= a) & (t <= b)] ** 2)); W = ((0, 25), (25, 50), (50, 100), (100, 200))
cases = [("2", "0.3"), ("10", "0.3"), ("2", "1"), ("10", "1")]; fig, ax = plt.subplots(4, 3, figsize=(13, 12))
for r, (b, g) in enumerate(cases):
    runs = {}
    for nm, f in (("G", "results/dual_tensor_prop_b%s_g%s_k0.3_dt0.05.npz" % (b, g)), ("KM", "results/dual_fock_prop_KM_b%s_g%s_k0.3.npz" % (b, g))):
        if os.path.exists(f): runs[nm] = np.load(f)
    z = runs["G"]; t, ex = z["t"], z["exact"]; full = len(t) == 401; print("== beta %s, g %s%s" % (b, g, "" if full else "   (G run diverged; stored to t = %.1f)" % t[-1]))
    if "KM" in runs: tx, ex = runs["KM"]["t"], runs["KM"]["exact"]
    else: tx = t
    om, a0 = spectrum(tx, ex[:, 0]); print("   exact peaks  ", peaks(om, a0), "  signal rms %.4f; exact min eig D/Q/G %s" % (ex[:, 0].std(), " ".join("%.1e" % v for v in ex[:, 1:4].min(0)))); k = (om > 0.1) & (om < 1.5)
    ax[r, 0].plot(tx, ex[:, 0], "k", lw=1.1, label="exact"); ax[r, 1].plot(om[k], a0[k], "k", lw=1.2, label="exact")
    for nm, col, lab in (("KM", "C0", "exact (Kubo-Mori) projector, exponential cost"), ("G", "C3", "Gaussian-reference projector, $M^6$")):
        if nm not in runs: continue
        z = runs[nm]; t, o = z["t"], z["obs"]; e = o[:, 0] - z["exact"][:, 0]; ok = len(t) == 401
        line = "   %-2s: max|E-E0| %.1e  max|N-N0| %.1e  max|S-S0| %.1e ; dipole rms err %s" % (nm, np.abs(o[:, 1] - o[0, 1]).max(), np.abs(o[:, 3] - o[0, 3]).max(), np.abs(o[:, 2] - o[0, 2]).max(), " ".join("%.4f" % rms(e, t, *w) for w in W if w[1] <= t[-1]))
        line += " ; min eig D/Q/G exact readout %s | 1st-order readout %s" % (" ".join("%.1e" % v for v in o[:, 4:7].min(0)), " ".join("%.1e" % v for v in o[:, 8:11].min(0)))
        if ok: _, a1 = spectrum(t, o[:, 0]); line += " ; cosine %.3f ; peaks %s" % (cosine(om, a0, a1), peaks(om, a1)); ax[r, 1].plot(om[k], a1[k], col, lw=1, label=lab)
        print(line); m_ = np.ones(len(t), bool) if ok else t <= 30; ax[r, 0].plot(t[m_], o[m_, 0], col, lw=0.9, label=lab + ("" if ok else " (shown to t = 30; diverges at t = 143)"))
        ax[r, 2].semilogy(t[1:], np.abs(o[1:, 1] - o[0, 1]) + 1e-12, col, lw=1, label="|E - E(0)|, " + nm); ax[r, 2].semilogy(t[1:], np.abs(o[1:, 3] - o[0, 3]) + 1e-12, col, lw=1, ls=":", label="|N - N(0)|, " + nm)
    ax[r, 0].set_title(r"$\beta$ = %s, interaction scale g = %s: dipole $\langle\mu_x\rangle$(t)" % (b, g), fontsize=10); ax[r, 1].set_title("dipole spectrum (Hann, 200 a.u.)" + ("" if full else "; Gaussian run diverged, not shown"), fontsize=10)
    ax[r, 2].set_title("energy (solid, Ha) and particle-number (dotted) error", fontsize=10); ax[r, 2].set_ylim(1e-9, 10); ax[r, 0].set_xlabel("t (a.u.)"); ax[r, 1].set_xlabel("frequency (Ha)"); ax[r, 2].set_xlabel("t (a.u.)")
ax[0, 0].legend(fontsize=7); ax[3, 0].legend(fontsize=7); ax[1, 2].legend(fontsize=7); ax[2, 2].legend(fontsize=7)
fig.suptitle("H$_4$/STO-3G, grand canonical, kick 0.3.  Rank-2 generator flow: state variable = one- and two-body parts of K, state = exp(-K)/Z;  densities read out exactly from K.", fontsize=10)
plt.tight_layout(); plt.savefig("docs/report-generator/prop.png", dpi=130)
