#!/usr/bin/env python3
r"""Collect every output of the visible-cumulant task into the Durian report: artifacts/agt_6838725f99fe/report/
results.json + figures, and a markdown copy of the tables (results/visible_report_tables.md) for the doc.
Every number is read from a run output (results/visible_*.json / .npz); nothing is typed in.
Spectrum protocol (identical for every trajectory): dipole sampled every 0.1 a.u. over 0..200 a.u., mean removed,
Hann window, zero-padded 8x, one-sided amplitude |FFT| * 2 / sum(window) (a pure sinusoid of amplitude A peaks at A).
Peaks: local maxima in 0.2..1.5 Ha, five largest.  Cosine: normalised inner product of the amplitude spectra over
0.1..1.5 Ha.  usage: tools/visible_report.py"""
import json, os, glob, sys, textwrap
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.signal import find_peaks

OUT = "artifacts/agt_6838725f99fe/report"; os.makedirs(OUT, exist_ok=True)
J = lambda p: json.load(open(p)) if os.path.exists(p) else None
def L(tag):
    p = "results/visible_prop_%s.npz" % tag
    return dict(np.load(p, allow_pickle=True)) if os.path.exists(p) else None
INK, MUTED = "#222222", "#6b6b6b"
SERIES = [("exact", "exact FCI", INK), ("F0P", "F0+P (rank 2, λ3=0)", "#257de0"), ("rank3", "rank 3 (λ4=0)", "#f47230"),
          ("vis_L1", "(X,Φ)+T, L=1 [new EOM]", "#00b894"), ("vis_L2", "(X,Φ)+T, L=2", "#f2a600"), ("vis_L3", "(X,Φ)+T, L=3", "#ee7fac")]
EXTRA = [("visnoT_L1", "(X,Φ) L=1, no T [ablation]"), ("f0HT", "F0+δ_H+T, no Φ [ablation]"), ("vis_L1_hid", "(X,Φ)+T L=1 + frozen hidden λ3(0) [diagnostic]"),
         ("vis_L1_rc03", "(X,Φ)+T L=1, lift rcond 0.03 [variant]"), ("vis_L3_rc03", "(X,Φ)+T L=3, lift rcond 0.03 [variant]")]
EXTRA_COL = {"vis_L3_rc03": "#6a4ce2"}
def spectrum(t, mu, tmax=200.0):
    k = t <= tmax + 1e-9; t, mu = t[k], mu[k]; w = np.hanning(len(mu)); x = (mu - mu.mean()) * w; n = 8 * len(mu)
    return 2 * np.pi * np.fft.rfftfreq(n, t[1] - t[0]), np.abs(np.fft.rfft(x, n)) * 2 / w.sum()
def peaks(om, a, k=5):
    m = (om > 0.2) & (om < 1.5); idx, _ = find_peaks(a[m]); idx = idx[np.argsort(a[m][idx])[::-1][:k]]
    return [(float(om[m][i]), float(a[m][i])) for i in idx]
def cosine(om, a, b):
    m = (om > 0.1) & (om < 1.5); return float(a[m] @ b[m] / np.linalg.norm(a[m]) / np.linalg.norm(b[m]))
f3 = lambda x: None if x is None else float("%.3g" % x)

tables, figures, metrics, caveats = [], [], [], []
md = []
# ------------------------------------------------------------------ Stage 1 + cost
s1 = J("results/visible_stage1_H4.json"); rows = []
if s1:
    rows.append(dict(item="rank(C_3) (γ3 → dγ2/dt), tol 1e-8", value=s1["rank_C3"], of=s1["dim_g2"], note="domain dim %d; rank/domain %.3f" % (s1["dim_g3"], s1["rank_C3"] / s1["dim_g3"])))
    rows.append(dict(item="rank(C_4) (γ4 → dγ3/dt), tol 1e-8", value=s1["rank_C4"], of=s1["dim_g3"], note="domain dim %d; rank/domain %.3f" % (s1["dim_g4"], s1["rank_C4"] / s1["dim_g4"])))
    for k, v in s1["krylov"].items():
        rows.append(dict(item="Krylov dim vs iteration, " + k, value=" → ".join(str(x) for x in v), of=s1["dim_g3"] if k.startswith("k=3") else s1["dim_g4"], note="saturates at %.1f%% of the full space after %d iteration(s)" % (100 * v[-1] / (s1["dim_g3"] if k.startswith("k=3") else s1["dim_g4"]), len(v) - 2)))
    for r in s1["visible_fraction"]:
        rows.append(dict(item="visible fraction of exact |λ3|² / |λ4|², %s" % r["state"], value="%.3f / %.3f" % (r["l3_visible_frac"], r["l4_visible_frac"]), of=1, note="|λ3| %.3f, |λ4| %.3f (packed norms)" % (r["l3_norm"], r["l4_norm"])))
br = {Lv: J("results/visible_bench_real_L%d.json" % Lv) for Lv in (1, 2, 3)}
for Lv, b in br.items():
    if not b: continue
    for st in ("ground", "Gibbs"):
        for k, v in b[st].items():
            if Lv > 1 and "L=" not in k: continue
            rows.append(dict(item="s per RHS, M=8, kicked %s: %s" % (st, k), value=f3(v), of=f3(b[st]["rank 3 (rate_herm, CUDA graph)"]), note="ratio to rank 3: %.2f" % (v / b[st]["rank 3 (rate_herm, CUDA graph)"])))
bs = J("results/visible_bench_scale.json")
if bs:
    for a in bs:
        rows.append(dict(item="synthetic M=%d: Φ-equation total (core+dsep+C3+lift)" % a["M"], value=f3(a["vis_total"]), of=f3(a["rank3"]), note="core %.4f, dsep %.4f, C3 %.4f, lift %.4f s; ratio to rank 3 %.2f" % (a["core"], a["dsep"], a["C3"], a["lift"], a["vis_total"] / a["rank3"])))
    for a, b in zip(bs[:-1], bs[1:]):
        e = lambda k: np.log(b[k] / a[k]) / np.log(b["M"] / a["M"])
        rows.append(dict(item="effective exponent M=%d→%d" % (a["M"], b["M"]), value="(X,Φ) %.2f" % e("vis_total"), of="rank 3 %.2f" % e("rank3"), note="d log t / d log M between the two sizes"))
tables.append(dict(title="Stage 1 visibility diagnostics and RHS cost (H4/STO-3G, M=8, N=4; FCI Gibbs kT=0.5)",
    columns=[dict(key="item", label="quantity", unit="", definition="What was measured. C_k is the linear map from γ_k to its contribution to dγ_{k-1}/dt (Wick list). Krylov dim = dimension of span{(L^T)^j C_k^T} after j iterations, L the stated generator. Spaces are Hermitian antisymmetric tensors packed on sorted index tuples (real dimension C(M,k)²)."),
             dict(key="value", label="value", unit="count or s", definition="Measured value: a rank, a list of dimensions per iteration, a fraction, or seconds per right-hand-side evaluation on the RTX 3090."),
             dict(key="of", label="reference", unit="count or s", definition="For ranks: the output-space dimension (the maximum possible rank). For Krylov rows: the full dimension of the γ_k space. For timings: the rank-3 time under the same conditions."),
             dict(key="note", label="note", unit="", definition="Context for reading the row.")], rows=rows,
    notes="Tolerance for all ranks/dimensions: singular value > 1e-8 × largest. k=3 generators: J_3 = Jacobian of the closed λ4=0 rank-3 flow at the Gibbs γ3 (5-point stencil, exact for a quartic) and D_3 = bare exact drift. k=4: exact −i[H,·] (γ5=0 at N=4, γ4 ≅ ρ). Timings: complex128, CUDA graphs, best of several; the synthetic rows use random tensors as in docs/RANK3-PROPAGATION.md and exclude the O(M^6) F0 part."))

# ------------------------------------------------------------------ propagation summaries
summ = {}; spec = {}
for st in ("Gibbs", "ground"):
    ex = L("%s_exact" % st)
    if ex is None: continue
    om, aex = spectrum(ex["t_s"], ex["mu"]); spec[st] = {"exact": (om, aex)}
    om1, aex1 = spectrum(ex["t_s"], ex["mu"], 100.0); spec100 = globals().setdefault("spec100", {}); spec100[st] = {"exact": (om1, aex1)}
    exmins = ex["mins"].min(axis=0)
    summ[st] = {"exact": dict(label="exact FCI", status="ok", t_end=float(ex["t_s"][-1]), peaks=peaks(om, aex), cos=1.0, cos100=1.0, peaks100=peaks(om1, aex1), mins=exmins.tolist(), tr1=float(np.abs(ex["tr1"]).max()), tr2=float(np.abs(ex["tr2"]).max()), dE=float(np.abs(ex["E"] - ex["E"][0]).max()),
                              osc=[float(ex["mu"][(ex["t_s"] >= a) & (ex["t_s"] <= b)].std()) for a, b in ((0, 25), (25, 50), (100, 200), (0, 5))])}
    for key, lab in [(k, l) for k, l, c in SERIES[1:]] + EXTRA:
        z = L("%s_%s" % (st, key))
        if z is None: continue
        n = len(z["mu"]); t = z["t_s"]; tend = float(t[-1]); d = dict(label=lab, status=str(z["status"]), t_end=tend, dt=float(z["dt"]))
        d["rms"] = [float(np.sqrt(np.mean((z["mu"][(t >= a) & (t <= b)] - ex["mu"][:n][(t >= a) & (t <= b)]) ** 2))) if tend >= b - 1e-6 and np.isfinite(z["mu"]).all() else None for a, b in ((0, 25), (25, 50), (100, 200), (0, 5))]
        if tend >= 200 - 1e-6 and np.isfinite(z["mu"]).all():
            o2, a2 = spectrum(t, z["mu"]); d["cos"] = cosine(om, aex, a2); d["peaks"] = peaks(o2, a2); spec[st][key] = (o2, a2)
        else: d["cos"] = None; d["peaks"] = []
        if tend >= 100 - 1e-6 and np.isfinite(z["mu"][t <= 100]).all():
            o3, a3 = spectrum(t, z["mu"], 100.0); d["cos100"] = cosine(om1, aex1, a3); d["peaks100"] = peaks(o3, a3); spec100[st][key] = (o3, a3)
        else: d["cos100"] = None; d["peaks100"] = []
        fin = np.isfinite(z["mins"]).all(axis=1)
        d["mins"] = z["mins"][fin].min(axis=0).tolist(); d["tr1"] = float(np.nanmax(np.abs(z["tr1"]))); d["tr2"] = float(np.nanmax(np.abs(z["tr2"])))
        d["dE"] = float(np.nanmax(np.abs(z["E"] - z["E"][0]))); d["nphi_max"] = float(np.nanmax(z["nphi"]))
        # first time any cone eigenvalue is below -1e-3
        bad = np.where(z["mins"].min(axis=1) < -1e-3)[0]; d["t_exit"] = float(z["t_d"][bad[0]]) if len(bad) else None
        d["t_active"] = int(z["t_active"]) if "t_active" in z else 0; d["t_calls"] = int(z["t_calls"]) if "t_calls" in z else 0; d["t_max"] = float(z["t_max"]) if "t_max" in z else 0.0
        summ[st][key] = d
import re
def theta_log(Lv):          # parse the run log lines of tools/visible_theta.py
    p = "results/visible_theta_H4_L%d.log" % Lv; o = {}
    if not os.path.exists(p): return None
    for ln in open(p):
        m = re.match(r"(\w+)\s+(\S+)\s+dt=([\d.]+)\s+\|X_back-X_0\|/\|X_0\| (\S+)\s+\|phi_back-phi_0\|/\|phi_0\| (\S+)\s+min cone eig at t=10: (\S+)", ln)
        if m: o["%s|%s|%g" % (m.group(1), m.group(2), float(m.group(3)))] = [float(m.group(4)), float(m.group(5)), float(m.group(6))]
    return o or None
th_ = {Lv: theta_log(Lv) for Lv in (1, 2, 3)}
thkey = {"F0P": (1, "F0+P"), "vis_L1": (1, "(X,Phi)+T"), "visnoT_L1": (1, "(X,Phi)"), "f0HT": (1, "F0+delta_H+T"), "vis_L2": (2, "(X,Phi)+T"), "vis_L3": (3, "(X,Phi)+T")}
def theta_of(st, key):
    if key not in thkey or not th_.get(thkey[key][0]): return None
    v = {k.split("|")[2]: x for k, x in th_[thkey[key][0]].items() if k.startswith("%s|%s|" % (st, thkey[key][1]))}
    return v or None
rows = []
for st in summ:
    for key, d in summ[st].items():
        tv = theta_of(st, key); small = min(tv, key=float) if tv else None
        rows.append(dict(state=st, model=d["label"], status=d["status"] + ("" if d["t_end"] >= 199.9 else " (stopped at t=%.1f)" % d["t_end"]),
                         rms0=f3(d["rms"][3]) if "rms" in d else 0.0, rms1=f3(d["rms"][0]) if "rms" in d else 0.0, rms2=f3(d["rms"][1]) if "rms" in d else 0.0, rms3=f3(d["rms"][2]) if "rms" in d else 0.0,
                         cos=f3(d["cos"]), cos100=f3(d.get("cos100")), tr1=f3(d["tr1"]), tr2=f3(d["tr2"]), minD=f3(d["mins"][0]), minQ=f3(d["mins"][1]), minG=f3(d["mins"][2]), dE=f3(d["dE"]),
                         t_exit=d.get("t_exit"), thX=f3(tv[small][0]) if tv else None, thPhi=f3(tv[small][1]) if tv else None,
                         peaks="; ".join("%.3f (%.3f)" % p for p in d["peaks"]), peaks100="; ".join("%.3f (%.3f)" % p for p in d.get("peaks100", []))))
    e = summ[st]["exact"]; rows.append(dict(state=st, model="exact oscillation rms in each window (scale for the rms errors)", status="", rms0=f3(e["osc"][3]), rms1=f3(e["osc"][0]), rms2=f3(e["osc"][1]), rms3=f3(e["osc"][2])))
cols = [("state", "state", "", "Initial state before the kick exp(-i 0.3 μ_x): FCI Gibbs state kT=0.5 (mixed, primary) or FCI ground state (pure)."),
        ("model", "model", "", "Equation propagated. exact = FCI density matrix; F0+P = rank-2 λ3=0 flow with min-norm contraction correction; rank 3 = λ4=0 flow; (X,Φ)+T = new EOM with L Krylov levels and the tangent-flow term T; ablations as labelled."),
        ("status", "status", "", "ok = ran 200 a.u.; DIVERGED = |γ2| exceeded 10× its initial norm or became non-finite (time given)."),
        ("rms0", "dipole rms err 0–5", "a.u.", "Root-mean-square of ⟨μ_x⟩_model(t) − ⟨μ_x⟩_exact(t) over the first 5 a.u. (added: the window in which the exact start still dominates)."),
        ("rms1", "dipole rms err 0–25", "a.u.", "Root-mean-square of ⟨μ_x⟩_model(t) − ⟨μ_x⟩_exact(t) over 0–25 a.u. (samples every 0.1 a.u.). Blank if the run ended before the window closed."),
        ("rms2", "dipole rms err 25–50", "a.u.", "Same over 25–50 a.u."), ("rms3", "dipole rms err 100–200", "a.u.", "Same over 100–200 a.u."),
        ("cos", "spectrum cosine", "", "Normalised inner product of the model and exact amplitude spectra over 0.1–1.5 Ha (200 a.u. Hann window, 8× zero padding). 1 = identical shape."),
        ("cos100", "spectrum cosine, 100 a.u. window", "", "Same from the first 100 a.u. only (resolution 0.126 Ha), available for every run that reached t = 100; used where a model did not reach 200 a.u."),
        ("tr1", "max |Tr γ1 − N|", "", "Largest deviation of the 1-RDM trace from N=4 over the run."), ("tr2", "max |Tr γ2 − N(N−1)|", "", "Largest deviation of Σ_pv γ2[p,v,p,v] from 12 over the run."),
        ("minD", "min eig D", "", "Smallest eigenvalue over the run of D = γ2 on sorted pairs (28×28). Compare with the exact row (the exact clearance), not with zero."),
        ("minQ", "min eig Q", "", "Same for the two-hole matrix Q."), ("minG", "min eig G", "", "Same for the particle-hole matrix G (64×64)."),
        ("dE", "max |E(t) − E(0)|", "Ha", "Largest energy drift, E = Σ h γ1 + ¼ Σ V γ2."),
        ("t_exit", "first t with eig < −1e-3", "a.u.", "First diagnostic time (every 0.5 a.u.) at which any of D, Q, G has an eigenvalue below −1e-3; blank = never."),
        ("thX", "Θ round-trip |ΔX|/|X|", "", "10 a.u. forward, Θ, 10 a.u., Θ: relative distance of X from its start, at the smaller of the two step sizes run."),
        ("thPhi", "Θ round-trip |Δφ|/|φ|", "", "Same for the visible vector φ (0 for models without φ)."),
        ("peaks", "spectrum peaks, 200 a.u. window: ω (amplitude)", "Ha (a.u.)", "Five largest local maxima of the 200 a.u. amplitude spectrum in 0.2–1.5 Ha, frequency and amplitude; empty if the run did not reach 200 a.u."),
        ("peaks100", "spectrum peaks, 100 a.u. window: ω (amplitude)", "Ha (a.u.)", "Same from the first 100 a.u.; empty if the run did not reach 100 a.u.")]
tables.append(dict(title="200 a.u. kicked propagation summary (kick exp(-i 0.3 μ_x) on the FCI state; no bath)", columns=[dict(key=a, label=b, unit=c, definition=d) for a, b, c, d in cols], rows=rows,
                   notes="All spectra from the same bath-free FCI states with identical sampling, window and padding. Rank-2 flows RK4 dt as launched (0.01 or 0.02; both agree to the printed digits over 20 a.u.), rank 3 dt = 0.02 with symmetry projection. Θ round trips at dt = 0.01 and 0.005 (the smaller is shown; both are in the method section)."))
# sum rules
srows = []
for Lv in (1, 2, 3):
    sr = J("results/visible_sumrules_H4_L%d.json" % Lv)
    if not sr: continue
    for st in ("Gibbs", "ground"):
        Rx = sr[st]["exact"]
        for k, R in sr[st].items():
            if k == "exact": continue
            proto, name = k.split("|")
            if st == "ground" and proto == "long" and False: continue
            r = dict(state=st, protocol=proto, model=name)
            for n in range(1, 6):
                if (st == "ground" or proto == "short") and n > 3: r["R%d" % n] = None
                else: r["R%d" % n] = f3(abs(R[n] - Rx[n]) / abs(Rx[n])) if n % 2 else f3(R[n])
            srows.append(r)
tables.append(dict(title="Short-time sum rules R_n = dⁿr/dtⁿ(0) of the dipole linear response (tools/sumrules.py protocol)",
    columns=[dict(key="state", label="state", unit="", definition="Exact FCI state the ±1e-3 kicks are applied to."),
             dict(key="protocol", label="fit protocol", unit="", definition="long: RK4 dt=2e-3, 0.4 a.u. window, degree-10 fit. short: dt=1e-4, 0.02 a.u. window, degree-7 fit. The same protocol is applied to every model in a row group."),
             dict(key="model", label="model", unit="", definition="Flow propagated from the exact RDMs (and exact φ) of each kicked state; 'exact traj (fit)' is the exact trajectory through the same fit (the fit's own resolution).")] +
            [dict(key="R%d" % n, label="R_%d" % n, unit="relative error" if n % 2 else "absolute (exact 0)", definition=("Relative error |R_n − R_n^exact|/|R_n^exact| of the odd moment (R_1 = f-sum rule M_1, R_3 = M_3, R_5 = M_5), exact value from commutators." if n % 2 else "Value of the even moment, which is exactly zero for a stationary real state; nonzero = broken time reversal or fit noise (≤1e-4).")) for n in range(1, 6)],
    rows=srows, notes="Ground-state rows report R_1..R_3 only. R_5 errors below ~0.4% are at the long fit's resolution; the short window resolves R_1, R_2 well and R_3 to ~2%."))
# rate-level table
crow = []
for Lv in (1, 2, 3):
    c = J("results/visible_checks_H4_L%d.json" % Lv)
    if not c: continue
    for st in ("kicked ground", "kicked Gibbs", "ground", "Gibbs"):
        d = c[st]; mk = "visible lambda_3 (lift), lambda_4 = 0   [THE MODEL]"
        crow.append(dict(L=Lv, state=st, vis=f3(d["visible_norm2_fraction"]), dphi=f3(d["norm_dPhi_exact"]), e_l4=f3(d["exact lambda_3, lambda_4 = 0"][0]), e_model=f3(d[mk][0]),
                         xdd_model=f3(d["Xdd_err (X,Phi) L=%d" % Lv][0]), xdd_f0p=f3(d["Xdd_err F0+P"][0]), xdd=f3(d["Xdd_err F0+P"][1])))
tables.append(dict(title="Rate-level errors at exact states (ground truth: FCI −i[H,ρ] and −[H,[H,ρ]])",
    columns=[dict(key="L", label="levels L", unit="", definition="Number of Krylov levels carried: Φ_j = C_3 D_3^j λ3, j = 0..L−1."), dict(key="state", label="state", unit="", definition="Exact state at which the rates are evaluated; 'kicked' = after exp(-i 0.3 μ_x). At the unkicked (stationary) states every exact rate is zero, so the entries are spurious motion."),
             dict(key="vis", label="visible |λ3|² fraction", unit="", definition="|B⁺B λ3|²/|λ3|²: share of the exact 3-cumulant norm that the L visible variables determine."),
             dict(key="dphi", label="|dΦ/dt| exact", unit="a.u.", definition="Frobenius norm of the exact rate of Φ = C_3[λ3] (finite difference along the exact ρ(t))."),
             dict(key="e_l4", label="error, exact λ3 with λ4=0", unit="a.u.", definition="|dΦ/dt(model) − exact| when only λ4 = 0 is imposed (λ3 exact): the part of the error no lift can remove."),
             dict(key="e_model", label="error, model", unit="a.u.", definition="Same with λ3 replaced by its lift from the visible variables and λ4 = 0: the model as propagated."),
             dict(key="xdd_model", label="|d²X/dt² error| (X,Φ)", unit="a.u.", definition="Error of the second time derivative of X = 2γ2 for the (X,Φ) flow started exactly."),
             dict(key="xdd_f0p", label="|d²X/dt² error| F0+P", unit="a.u.", definition="Same for the F0+P baseline."), dict(key="xdd", label="|d²X/dt²| exact", unit="a.u.", definition="Norm of the exact second derivative (0 at stationary states).")], rows=crow,
    notes="With exact λ3 and exact γ4 the formula reproduces the exact dΦ/dt to 1e-10 relative (derivation check, results/visible_checks_H4_L1.log)."))
exr = J("results/visible_extensivity.json")
if exr:
    tables.append(dict(title="Extensivity screen at the rate level: product states of H3 ⊕ (non-interacting 1-electron fragment), against isolated H3",
        columns=[dict(key="case", label="state | Φ scale c | flow", unit="", definition="pure = kicked H3 ground ⊗ pure spectator; mixed = kicked H3 Gibbs ⊗ mixed spectator. c scales the exact (additive) Φ: c=1 is the exact manifold, c=0.5 is off it with inputs still additive."),
                 dict(key="cross_l2", label="cross-fragment |dλ2/dt|", unit="a.u.", definition="Norm of the λ2 rate on elements whose four indices are not all in one fragment. Must be 0 for an extensive closure."),
                 dict(key="cross_Phi", label="cross-fragment |dΦ/dt|", unit="a.u.", definition="Norm of the Φ rate outside the fragment-diagonal pair blocks. Must be 0."),
                 dict(key="spect_l2", label="spectator change of dλ2/dt (A block)", unit="a.u.", definition="Norm of (A-block of the rate in the combined system) − (rate of the isolated fragment A). Must be 0."),
                 dict(key="spect_Phi", label="spectator change of dΦ/dt (A block)", unit="a.u.", definition="Same for the Φ rate."),
                 dict(key="n_l2", label="|dλ2/dt| isolated", unit="a.u.", definition="Scale: norm of the isolated-fragment λ2 rate."), dict(key="n_Phi", label="|dΦ/dt| isolated", unit="a.u.", definition="Scale: norm of the isolated-fragment Φ rate.")],
        rows=[dict(case=k, **{a: f3(v[a]) for a in ("cross_l2", "cross_Phi", "spect_l2", "spect_Phi", "n_l2", "n_Phi")}) for k, v in exr.items()],
        notes="'(X,Phi) no P_perp' omits the min-norm projection of the Φ rate: it isolates the lift and the λ4=0 Φ equation. Level L=1."))

# ------------------------------------------------------------------ figures
for st in summ:
    ex = L("%s_exact" % st); fig, ax = plt.subplots(3, 1, figsize=(11, 11), gridspec_kw=dict(height_ratios=[1, 1, 1.3]))
    W = 200 if all(k in spec[st] for k in ("F0P", "rank3")) else 100; SP = spec[st] if W == 200 else spec100[st]; PK = "peaks" if W == 200 else "peaks100"; CK = "cos" if W == 200 else "cos100"
    SER = SERIES + [(k, dict(EXTRA)[k], c) for k, c in EXTRA_COL.items() if k in summ[st]]
    best = [k for k, l, c in SERIES[1:] if k in summ[st]]
    for a, (t0, t1) in zip(ax[:2], ((0, 50), (100, 200))):
        for key, lab, col in SER:
            z = ex if key == "exact" else L("%s_%s" % (st, key))
            if z is None: continue
            m = (z["t_s"] >= t0) & (z["t_s"] <= t1) & np.isfinite(z["mu"])
            if key != "exact": m &= np.abs(z["mu"] - ex["mu"][:len(z["mu"])]) < 1.5
            a.plot(z["t_s"][m], z["mu"][m], color=col, lw=2.2 if key == "exact" else 1.4, label=lab, zorder=5 if key == "exact" else 3)
        a.set_xlim(t0, t1); a.set_xlabel("time (a.u.)"); a.set_ylabel("dipole ⟨μ_x⟩ (a.u.)"); a.grid(alpha=0.25, lw=0.5)
        yl = ex["mu"][(ex["t_s"] >= t0) & (ex["t_s"] <= t1)]; a.set_ylim(yl.min() - 0.6 * np.ptp(yl), yl.max() + 0.6 * np.ptp(yl))
    ax[0].legend(ncol=3, fontsize=8.5, frameon=False, loc="upper right")
    a = ax[2]
    for key, lab, col in SER:
        if key not in SP: continue
        om, am = SP[key]; m = (om > 0.2) & (om < 1.2); a.plot(om[m], am[m], color=col, lw=2.2 if key == "exact" else 1.4, label=lab, zorder=5 if key == "exact" else 3)
        for i, (w0, a0) in enumerate(summ[st][key][PK][:3 if key != "exact" else 5]):
            if key in ("exact", "F0P", "rank3", "vis_L1"): a.annotate("%.3f\n(%.3f)" % (w0, a0), (w0, a0), textcoords="offset points", xytext=(0, 4), ha="center", fontsize=6.5, color=INK if key == "exact" else MUTED)
            if key != "exact": a.plot([w0], [a0], "o", ms=4, color=col)
    a.set_xlim(0.2, 1.2); a.set_xlabel("frequency ω (Ha)"); a.set_ylabel("dipole amplitude (a.u.)"); a.grid(alpha=0.25, lw=0.5); a.legend(fontsize=8.5, frameon=False)
    missing = [l for k, l, c in SER[1:] if k in summ[st] and k not in SP]
    if missing: a.text(0.01, 0.97, textwrap.fill("%d a.u. window. No spectrum (run diverged earlier): " % W + "; ".join("%s at t=%.0f" % (summ[st][k]["label"], summ[st][k]["t_end"]) for k, l, c in SER[1:] if k in summ[st] and k not in SP), 120), transform=a.transAxes, fontsize=7.5, va="top", color=MUTED)
    v1 = summ[st].get("vis_L1"); f0 = summ[st].get("F0P"); r3_ = summ[st].get("rank3")
    cs_ = lambda d: "n/a" if d is None or d.get(CK) is None else "%.2f" % d[CK]
    ttl = "%s: spectrum cosine vs exact (%d a.u. window) — F0+P %s, rank 3 %s, new (X,Φ)+T L=1 %s" % ("Gibbs kT=0.5 (mixed)" if st == "Gibbs" else "Ground state (pure)", W, cs_(f0), cs_(r3_), cs_(v1) if v1 and v1.get(CK) is not None else "none (diverged at t=%.0f)" % v1["t_end"] if v1 else "n/a")

    fig.suptitle(ttl.replace(" — ", "\n"), fontsize=11); a.set_ylim(0, a.get_ylim()[1] * 1.3); fig.tight_layout(rect=(0, 0, 1, 0.96)); p = "%s/dipole_spectrum_%s.png" % (OUT, st); fig.savefig(p, dpi=140); plt.close(fig)
    figures.append(dict(path=os.path.basename(p), title="Kicked dipole and spectrum, %s" % ("FCI Gibbs state kT=0.5 (primary, mixed row)" if st == "Gibbs" else "FCI ground state (pure row)"),
        caption="Top and middle: ⟨μ_x⟩(t) after the wavefunction kick exp(-i 0.3 μ_x), 0–50 and 100–200 a.u.; black is exact FCI. A model curve stops where its run diverged; points more than 1.5 a.u. from exact are not drawn. Bottom: Hann-windowed amplitude spectra of the first %d a.u. (the longest window both baselines reached)" % W + " with the largest peaks annotated as frequency (amplitude); a model that did not reach the end of that window has no spectrum and is listed in the panel. A good closure overlies the black line in all three panels."))
# positivity / Phi-growth figure
fig, axs = plt.subplots(2, 2, figsize=(11, 7), sharex=True)
for j, st in enumerate(s for s in ("Gibbs", "ground") if s in summ):
    for key, lab, col in SERIES + [(k, dict(EXTRA)[k], c) for k, c in EXTRA_COL.items()]:
        z = L("%s_%s" % (st, key))
        if z is None: continue
        axs[0, j].plot(z["t_d"], z["mins"].min(axis=1), color=col, lw=2 if key == "exact" else 1.3, label=lab)
        if key.startswith("vis"): axs[1, j].plot(z["t_d"], z["nphi"], color=col, lw=1.3, label=lab)
    axs[0, j].set_yscale("symlog", linthresh=1e-3); axs[0, j].set_ylim(-2, 0.1); axs[0, j].axhline(0, color=MUTED, lw=0.6)
    axs[0, j].set_title("%s" % ("Gibbs kT=0.5" if st == "Gibbs" else "ground state"), fontsize=10); axs[0, j].set_ylabel("smallest eigenvalue of D, Q, G"); axs[0, j].grid(alpha=0.25, lw=0.5)
    axs[1, j].set_yscale("log"); axs[1, j].set_ylabel("|φ| (norm of the visible vector)"); axs[1, j].set_xlabel("time (a.u.)"); axs[1, j].grid(alpha=0.25, lw=0.5)
axs[0, 0].legend(fontsize=7.5, frameon=False, loc="upper right", bbox_to_anchor=(1.0, 0.62)); axs[1, 0].legend(fontsize=7.5, frameon=False)
fig.suptitle("The visible variable φ grows without bound and drags the (X,Φ) flows out of the D/Q/G cones; the tangent term does not hold them", fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.96)); fig.savefig("%s/positivity_phi_growth.png" % OUT, dpi=140); plt.close(fig)
figures.append(dict(path="positivity_phi_growth.png", title="Cone clearance and growth of the visible variable",
    caption="Top: smallest eigenvalue among D, Q, G along each run (symmetric-log axis, linear within ±1e-3); the black exact curve is the clearance to compare with. Bottom: norm of the visible vector φ (first block = Φ_perp) for the (X,Φ) runs. Left Gibbs, right ground. Curves end where a run diverged."))
# stage-1 figure
if s1:
    fig, a = plt.subplots(figsize=(7, 4.2))
    for (k, v), col in zip(s1["krylov"].items(), ("#257de0", "#f47230", "#00b894")):
        full = s1["dim_g3"] if k.startswith("k=3") else s1["dim_g4"]; a.plot(range(len(v)), np.array(v) / full, "o-", color=col, lw=1.6, ms=5, label=k)
    a.axhline(1, color=MUTED, lw=0.6); a.set_xlabel("Krylov iteration n"); a.set_ylabel("dim K_n / dim(γ_k space)"); a.set_ylim(0, 1.05); a.grid(alpha=0.25, lw=0.5); a.legend(fontsize=7.5, frameon=False, loc="lower right")
    a.set_title("The visible space does not close: it fills ≥96% of γ_k in 3–5 iterations", fontsize=10); fig.tight_layout(); fig.savefig("%s/krylov_dimension.png" % OUT, dpi=140); plt.close(fig)
    figures.append(dict(path="krylov_dimension.png", title="Stage 1: Krylov dimension of the visible space vs iteration (M=8, Gibbs)", caption="Dimension of span{(L^T)^j C_k^T, j ≤ n} divided by the dimension of the packed Hermitian γ_k space (3136 for k=3, 4900 for k=4). n=0 is rank(C_k). A small closed visible space would plateau low; all three curves climb to near 1."))

json.dump(dict(summ=summ), open("results/visible_report_summary.json", "w"), indent=1, default=float)
# ------------------------------------------------------------------ stability table, headline, metrics, method, caveats
jrows = []
for p in sorted(glob.glob("results/visible_jacobian_L*.json")):
    jz = J(p)
    for k, d in jz.items():
        if "|" not in k: continue
        st, nm = k.split("|"); jrows.append(dict(state=st, model=nm + ("" if jz["rcond"] == 1e-8 else ", lift rcond %g" % jz["rcond"]), dim=d["dim"], sx=f3(d["static_rate_X"]), sphi=f3(d["static_rate_phi"]), maxre=f3(d["max_re"]),
                                                 efold=f3(1 / d["max_re"]) if d["max_re"] > 1e-6 else None, nun=d["n_unstable"]))
if jrows:
    tables.append(dict(title="Linear stability of the flows at the exact unkicked FCI states (Jacobian eigenvalues)",
        columns=[dict(key="state", label="state", unit="", definition="Exact FCI state (with exact φ) at which the rate is linearised."), dict(key="model", label="model", unit="", definition="Flow linearised (no tangent term). F0+delta_H is the rank-2 λ3=0 flow with the min-norm contraction+energy correction."),
                 dict(key="dim", label="state dimension", unit="", definition="Number of real coordinates of (X, φ)."),
                 dict(key="sx", label="static |dX/dt|", unit="a.u.", definition="Norm of the X rate at the exact stationary state (exact value 0): spurious motion of X."),
                 dict(key="sphi", label="static |dΦ/dt|", unit="a.u.", definition="Norm of the φ rate at the exact stationary state (exact value 0): spurious drift of the visible variable."),
                 dict(key="maxre", label="max Re(eigenvalue)", unit="1/a.u.", definition="Largest real part of the Jacobian eigenvalues: exponential growth rate of the most unstable mode; 0 for a stable reversible flow."),
                 dict(key="efold", label="e-folding time", unit="a.u.", definition="1 / max Re(eigenvalue); blank if no growing mode."), dict(key="nun", label="growing modes", unit="count", definition="Number of eigenvalues with real part > 1e-6.")],
        rows=jrows, notes="Jacobian by a 5-point stencil (exact for the quartic rate). Reversible flows have eigenvalues in ± pairs, so any real part is an instability."))
sr1 = J("results/visible_sumrules_H4_L1.json"); th1 = th_.get(1)
def sr(st, name, n, proto="long"):
    R = sr1[st]["%s|%s" % (proto, name)]; Rx = sr1[st]["exact"]; return abs(R[n] - Rx[n]) / abs(Rx[n]) if n % 2 else abs(R[n])
G_, g_ = summ.get("Gibbs", {}), summ.get("ground", {})
gv, gf, gr = G_.get("vis_L1"), G_.get("F0P"), G_.get("rank3"); pv, pf, pr = g_.get("vis_L1"), g_.get("F0P"), g_.get("rank3")
b1 = br.get(1); jl1 = J("results/visible_jacobian_L1.json")
M = lambda name, value, unit, target, definition, ok: metrics.append(dict(name=name, value=value, unit=unit, target=target, definition=definition, **{"pass": bool(ok)}))
if s1:
    M("rank(C_3) at M=8", s1["rank_C3"], "of %d" % s1["dim_g2"], "report", "Rank of the linear map γ3 → its contribution to dγ2/dt on packed Hermitian antisymmetric tensors (tolerance 1e-8).", True)
    M("rank(C_4) at M=8", s1["rank_C4"], "of %d" % s1["dim_g3"], "report", "Rank of the linear map γ4 → its contribution to dγ3/dt.", True)
    k3 = s1["krylov"]["k=3, J_3 (closed rank-3 flow, lambda_4=0, linearised at Gibbs)"]
    M("Krylov saturation of the visible space, k=3", f3(k3[-1] / s1["dim_g3"]), "fraction of γ3 space", "a small closed space (≪ 1)", "Dimension at which span{(J_3^T)^j C_3^T} stops growing, divided by dim γ3 = 3136. Dimensions per iteration: %s." % k3, k3[-1] / s1["dim_g3"] < 0.5)
if sr1:
    nv, nvT = "(X,Phi) L=1", "(X,Phi)+T L=1"
    M("Gibbs R_1 (f-sum rule) relative error, new EOM", f3(sr("Gibbs", nvT, 1)), "", "≤ 1e-5 (fit resolution ~1e-6)", "Relative error of the first short-time moment of the dipole response vs the exact commutator value.", sr("Gibbs", nvT, 1) < 1e-5)
    M("Gibbs |R_2|, |R_4|, new EOM", "%.1e, %.1e" % (sr("Gibbs", nvT, 2), sr("Gibbs", nvT, 4)), "a.u.", "< 1e-4 (fit noise)", "Even moments, exactly zero for a reversible flow from a real stationary state.", sr("Gibbs", nvT, 2) < 1e-4 and sr("Gibbs", nvT, 4) < 1e-4)
    M("Gibbs M_3 relative error, new EOM", f3(sr("Gibbs", nvT, 3)), "", "below F0+P (%.2e, same protocol)" % sr("Gibbs", "F0+P", 3), "Relative error of R_3 (third spectral moment). Rank 3+P under the same protocol: %.2e." % sr("Gibbs", "rank 3+P", 3), sr("Gibbs", nvT, 3) < sr("Gibbs", "F0+P", 3))
    M("Ground M_3 relative error, new EOM (with T / without T)", "%.2e / %.2e" % (sr("ground", nvT, 3), sr("ground", nv, 3)), "", "below F0+P (%.2e, same protocol)" % sr("ground", "F0+P", 3), "As above at the pure ground state, long protocol (dt 2e-3, 0.4 a.u., degree 10). Short protocol: %.2e / %.2e vs F0+P %.2e." % (sr("ground", nvT, 3, "short"), sr("ground", nv, 3, "short"), sr("ground", "F0+P", 3, "short")), sr("ground", nvT, 3) < sr("ground", "F0+P", 3))
    M("Ground R_1 relative error and |R_2|, new EOM", "%.1e, %.1e" % (sr("ground", nvT, 1), sr("ground", nvT, 2)), "", "≤ 1e-5 and < 1e-4", "First moment error and second moment at the ground state.", sr("ground", nvT, 1) < 1e-5 and sr("ground", nvT, 2) < 1e-4)
for st, v, f, r in (("Gibbs", gv, gf, gr), ("ground", pv, pf, pr)):
    if not v: continue
    M("%s: new EOM reaches 200 a.u." % st, f3(v["t_end"]), "a.u.", "200", "Time at which the (X,Φ)+T L=1 run ended (%s). F0+P ended at %.1f, rank 3 at %.1f." % (v["status"], f["t_end"], r["t_end"]), v["t_end"] >= 199.9)
    M("%s: spectrum cosine vs exact, new EOM" % st, v.get("cos"), "", "above F0+P (%s; rank 3 %s)" % (f3(f.get("cos")) if f.get("cos") is not None else "100 a.u. window %s" % f3(f.get("cos100")), f3(r.get("cos")) if r.get("cos") is not None else "100 a.u. window %s" % f3(r.get("cos100"))), "Cosine of the 200 a.u. dipole amplitude spectrum with the exact one; null = no spectrum because the run diverged.", v.get("cos") is not None and f.get("cos") is not None and v["cos"] > f["cos"])
    M("%s: dipole rms error 0–5 a.u., new EOM" % st, f3(v["rms"][3]), "a.u.", "below F0+P (%.3g; rank 3 %.3g)" % (f["rms"][3], r["rms"][3]), "Root-mean-square dipole error over the first 5 a.u.", v["rms"][3] is not None and v["rms"][3] < f["rms"][3])
    M("%s: dipole rms error 0–25 a.u., new EOM" % st, f3(v["rms"][0]), "a.u.", "below F0+P (%.3g; rank 3 %.3g)" % (f["rms"][0], r["rms"][0]), "Root-mean-square dipole error over 0–25 a.u.", v["rms"][0] is not None and v["rms"][0] < f["rms"][0])
    M("%s: first time a D/Q/G eigenvalue is below −1e-3, new EOM" % st, v["t_exit"], "a.u.", "never (F0+P: %s)" % f["t_exit"], "Positivity: first diagnostic time at which the run is outside a cone by more than 1e-3. Exact clearance D/Q/G: %.1e/%.1e/%.1e." % tuple(summ[st]["exact"]["mins"]), v["t_exit"] is None)
    M("%s: max energy drift and trace errors, new EOM" % st, "%.1e Ha; %.1e, %.1e" % (v["dE"], v["tr1"], v["tr2"]), "", "round-off", "max |E(t)−E(0)|; max |Tr γ1 − N|; max |Tr γ2 − N(N−1)| over the run. F0+P energy drift: %.1e Ha." % f["dE"], v["dE"] < 1e-9 and v["tr2"] < 1e-9)
    tv = theta_of(st, "vis_L1")
    if tv: M("%s: Θ round-trip error (10 a.u. each way), new EOM" % st, "; ".join("dt=%s: X %.1e, φ %.1e" % (k, x[0], x[1]) for k, x in sorted(tv.items(), key=lambda kv: -float(kv[0]))), "relative", "RK4-truncation level, falling ~16× per halving of dt", "|X_back − X_0|/|X_0| and |φ_back − φ_0|/|φ_0| after forward 10 a.u., Θ, 10 a.u., Θ.", max(x[0] for x in tv.values()) < 1e-3)
if b1:
    k = "(X,Phi)+T L=1 (graph)"; M("RHS cost at M=8, new EOM (kicked ground / Gibbs)", "%.4f / %.4f" % (b1["ground"][k], b1["Gibbs"][k]), "s per evaluation", "≪ rank 3 (%.4f s measured here; 0.044 s quoted with bath)" % b1["Gibbs"]["rank 3 (rate_herm, CUDA graph)"], "Wall time per right-hand-side evaluation, RTX 3090, complex128, CUDA graph, best of 5×20.", b1["Gibbs"][k] < 0.5 * b1["Gibbs"]["rank 3 (rate_herm, CUDA graph)"])
if bs and len(bs) > 1:
    a, b = bs[-2], bs[-1]; e = lambda k: float(np.log(b[k] / a[k]) / np.log(b["M"] / a["M"]))
    M("M-scaling exponent of the Φ equation (M=%d→%d)" % (a["M"], b["M"]), f3(e("vis_total")), "d log t / d log M", "below rank 3 (%.2f measured; formal M^8)" % e("rank3"), "Effective exponent of the measured time of the reference implementation on synthetic tensors. Formal scaling is O(M^8), the same six O(M^8) contractions as rank 3.", e("vis_total") < e("rank3") - 0.5)
if jl1 and "Gibbs|(X,Phi) L=1" in jl1:
    d = jl1["Gibbs|(X,Phi) L=1"]; M("Largest growth rate of the linearised new EOM at the exact Gibbs state", f3(d["max_re"]), "1/a.u.", "0 (F0+δ_H: %s)" % f3(jl1.get("Gibbs|F0+delta_H", {}).get("max_re")), "max Re of the Jacobian eigenvalues of the (X,Φ) L=1 flow; %d growing modes of %d." % (d["n_unstable"], d["dim"]), d["max_re"] < 1e-6)
if exr:
    d = exr["mixed|1|(X,Phi)"]; M("Extensivity: cross-fragment |dΦ/dt| on a product state (exact inputs)", f3(d["cross_Phi"]), "a.u. (scale %.3g)" % d["n_Phi"], "0", "Norm of the Φ rate on cross-fragment elements for H3 ⊕ spectator, mixed product state. Without the min-norm projection P_perp: %.1e." % exr["mixed|1|(X,Phi) no P_perp"]["cross_Phi"], d["cross_Phi"] < 1e-10)
json.dump(dict(tables=tables, figures=figures, metrics=metrics), open("results/visible_report_parts.json", "w"), indent=1, default=float)
# markdown copy of the tables
for tb in tables:
    md.append("\n**%s**\n" % tb["title"]); ks = [c["key"] for c in tb["columns"]]
    md.append("| " + " | ".join(c["label"] + (" [%s]" % c["unit"] if c["unit"] else "") for c in tb["columns"]) + " |"); md.append("|" + "---|" * len(ks))
    for r in tb["rows"]: md.append("| " + " | ".join("" if r.get(k) is None else ("%.3g" % r[k] if isinstance(r[k], float) else str(r[k])) for k in ks) + " |")
    md.append("\n" + tb["notes"])
open("results/visible_report_tables.md", "w").write("\n".join(md))
print("\n".join(md)[:200000])
print("\nMETRICS"); [print("  [%s] %s = %s %s (target %s)" % ("PASS" if m["pass"] else "FAIL", m["name"], m["value"], m["unit"], m["target"])) for m in metrics]


# ------------------------------------------------------------------ results.json
def g(d, k, fmt="%.3g"): return "n/a" if d is None or d.get(k) is None else fmt % d[k]
jget = lambda Lv, key, rc="": (J("results/visible_jacobian_L%d%s.json" % (Lv, rc)) or {}).get(key, {})
k3 = s1["krylov"]["k=3, J_3 (closed rank-3 flow, lambda_4=0, linearised at Gibbs)"]; k4 = s1["krylov"]["k=4, L_4 = exact -i[H,.] (gamma_5 = 0 at N = 4)"]
cost = ("Cost: the reference implementation takes %.3f s per evaluation at M=8 against %.3f s for rank 3 (same GPU, same conditions) and has the same O(M^8) contractions, so the cost target is missed. "
        % (b1["Gibbs"]["(X,Phi)+T L=1 (graph)"], b1["Gibbs"]["rank 3 (rate_herm, CUDA graph)"])) if b1 else ""
headline = (
    "Negative result for the spectrum, with one clean positive at short time. The rank-2 EOM carrying the visible 3-cumulant Phi = C_3[lambda_3] (state (X, Phi_perp), lambda_4 = 0, min-norm lift) plus the "
    "tangent-flow term does NOT improve the 200 a.u. dipole spectrum: started exactly from the kicked FCI Gibbs state (kT = 0.5) it diverges at t = %.1f a.u. (ground state: t = %.1f a.u.), so it has no 200 a.u. "
    "spectrum at all, while F0+P reaches 200 a.u. at Gibbs with spectrum cosine %s and rank 3 with %s. The cause is a linear instability of the (X, Phi) flow itself: at the exact Gibbs state its Jacobian has %d "
    "growing modes with largest rate %.3f/a.u. (F0+delta_H: %.4f/a.u.), on top of a static spurious drift |dPhi/dt| = %.3f; Phi grows secularly and leaves the D/Q/G cones at t = %s a.u. Carrying more Krylov "
    "levels (Phi_j = C_3 D_3^j lambda_3) makes it worse (L = 2, 3 diverge at t = %.1f, %.1f a.u.; growth rates %.2f, %.2f/a.u.), and Stage 1 explains why no small set closes: rank(C_3) = %d of %d, rank(C_4) = %d of %d, "
    "and the Krylov dimension climbs %s of %d (k=3) and %s of %d (k=4). The tangent-flow term is reversible and conservative but does not hold positivity (with it the ground-state run still exits the cones at t = %s a.u.; "
    "F0+delta_H+T at t = %s). What does work: the exact start of Phi makes the short-time response much better than F0+P -- the M_3 sum-rule error falls from %.1e to %.1e at Gibbs and from %.1e to %.1e at the ground "
    "state, R_1 stays exact (%.0e) and the even moments stay at fit noise, the 0-5 a.u. dipole error is %.4f vs %.4f (Gibbs) -- and energy, traces and time-reversal symmetry are exact to round-off / RK4 order. %s"
    "Extensivity fails through the min-norm contraction projector shared with F0+P."
    % (gv["t_end"], pv["t_end"], g(gf, "cos", "%.2f"), g(gr, "cos", "%.2f"), jget(1, "Gibbs|(X,Phi) L=1")["n_unstable"], jget(1, "Gibbs|(X,Phi) L=1")["max_re"], jget(1, "Gibbs|F0+delta_H")["max_re"],
       jget(1, "Gibbs|(X,Phi) L=1")["static_rate_phi"], gv["t_exit"], G_["vis_L2"]["t_end"], G_["vis_L3"]["t_end"], jget(2, "Gibbs|(X,Phi) L=2")["max_re"], jget(3, "Gibbs|(X,Phi) L=3")["max_re"],
       s1["rank_C3"], s1["dim_g2"], s1["rank_C4"], s1["dim_g3"], " → ".join(map(str, k3)), s1["dim_g3"], " → ".join(map(str, k4)), s1["dim_g4"], pv["t_exit"], g_["f0HT"]["t_exit"],
       sr("Gibbs", "F0+P", 3), sr("Gibbs", "(X,Phi)+T L=1", 3), sr("ground", "F0+P", 3), sr("ground", "(X,Phi)+T L=1", 3), sr("Gibbs", "(X,Phi)+T L=1", 1), gv["rms"][3], gf["rms"][3], cost))
method = [
 dict(title="System, states, probe", body="H4 asymmetric trapezoid (`cs.H4`), STO-3G, M = 8 spin orbitals, N = 4, FCI sector dimension 70. No bath anywhere. States: FCI Gibbs state at kT = 0.5 Ha (mixed, primary) and FCI ground state (pure). Probe: the wavefunction-level kick `exp(-i 0.3 mu_x)` applied to the density operator; all RDMs (and the exact start of Phi) are computed from the kicked state. Nothing is ever added to an RDM. Start commit 4c18346."),
 dict(title="Equations propagated (new EOM)", body="State `(X, Phi_perp)`: `X = 2 gamma_2` on sorted pairs (28x28) and the contraction-free, energy-free part of `Phi = C_3[lambda_3]`.\n\n`dX/dt = F0(X) + delta_H(X) + Phi_perp + T`, with `F0` the exact rank-2 EOM with lambda_3 = 0, `delta_H = C^+(exact gamma_1-rate residual, energy residual)` algebraic.\n\n`dPhi_perp/dt = P_perp C_3[ D_3[sep_3 + l3vis] + C_4[sep_4(gamma_1, lambda_2, l3vis)] - d sep_3/dt ]`, `l3vis = C_3^+ (delta_H + Phi_perp)` (min-norm lift, fixed V-only pseudo-inverse).\n\nApproximations: lambda_4 = 0; lambda_3 -> its visible part inside the Phi equation (hidden part and memory dropped); the tangent term T. Start `Phi_perp(0) = P_perp C_3[lambda_3^exact]`. Levels L > 1 add `Phi_j = C_3 D_3^j lambda_3`. Full statement with every symbol: `docs/VISIBLE-CUMULANT.md`; code `tools/visible_flow.py`."),
 dict(title="Tangent-flow term", body="`g(x) = exp(-(x/eps)^2)`, eps = 1e-3. Three Gauss-Seidel sweeps over P in (D, Q, G) of `F <- F - P_perp adj_P(g(P)^{1/2} Pdot(F) g(P)^{1/2})/s_P`, s_P = 1/4, 1/4, 1; `T = F_final - F_initial`. Pdot is evaluated from the current corrected rate inside each sweep (truncated iteration, not an implicit solve). T lies in ker C, so contraction and energy are conserved; T = 0 identically when every eigenvalue is >> eps."),
 dict(title="Stage 1", body="`tools/visible_stage1.py`. C_3 and C_4 built as dense real matrices on packed Hermitian antisymmetric tensors (dimensions 784, 3136, 4900) from the Wick lists `wick.terms(2)` (8 gamma_3 terms) and `wick.terms(3)` (12 gamma_4 terms, core form checked against the list at 4e-15). Krylov spaces `span{(L^T)^j C_k^T}` with L = Jacobian of the closed lambda_4 = 0 rank-3 flow at the Gibbs gamma_3 (5-point stencil), L = bare drift D_3, and for k = 4 the exact `-i[H,.]` (gamma_5 = 0 at N = 4; packed gamma_4 is a bijective image of rho). Tolerance 1e-8 relative."),
 dict(title="Sum rules", body="`tools/visible_sumrules.py`, protocol of `tools/sumrules.py`: kicks ±1e-3, every closure propagated from the exact RDMs (and exact Phi) of each kicked state, `R_n` from a polynomial fit. long: RK4 dt = 2e-3, 0.4 a.u., degree 10. short: dt = 1e-4, 0.02 a.u., degree 7. F0+P, rank 3 and rank 3+P were recomputed under the same protocols in the same run."),
 dict(title="200 a.u. propagations and spectra", body="`tools/visible_propagate.py STATE VARIANT 200 dt`. RK4; rank-2 flows at dt = 0.01 or 0.02 (20 a.u. trial runs at 0.02, 0.01 and 0.005 agree to the printed digits), rank 3 at dt = 0.02 with the symmetry projection of docs/RANK3-PROPAGATION.md. A run is stopped and marked DIVERGED when |gamma_2| exceeds 10x its initial norm. Dipole sampled every 0.1 a.u.; traces, D/Q/G eigenvalues and energy every 0.5 a.u. Spectra: mean removed, Hann window, 8x zero padding, identical for exact FCI and every model; cosine over 0.1-1.5 Ha. Because no model reaches 200 a.u. from the ground state, the ground-state figure and the 'cos100' column use the first 100 a.u."),
 dict(title="Reversibility, stability, screens", body="Theta: `(X, Phi_j) -> (X*, (-1)^(j+1) Phi_j*)`. Round trip 10 a.u. forward, Theta, 10 a.u., Theta at dt = 0.01 and 0.005 (`tools/visible_theta.py`; the advice suggested 0.004/0.002, the coarser pair was used for GPU time and already shows the RK4 scaling). Pointwise parity of the rate checked at four states (`tools/visible_checks.py`). Linear stability: Jacobian eigenvalues at the exact unkicked states (`tools/visible_jacobian.py`). Lipschitz: finite-difference quotients over six decades. Extensivity: direct-sum H3 + one-electron spectator product states vs isolated H3 (`tools/visible_extensivity.py`)."),
 dict(title="Cost", body="`tools/visible_bench.py real` (H4, CUDA graphs, best of 5x20) and `scale 8 10 12 14 16` (synthetic tensors, best of 3), RTX 3090, complex128. The Phi equation evaluates the same rank-3 drift and collision cores as the closed rank-3 flow on the M^6 tensor sep_3 + l3vis, so it has the same six O(M^8) contractions; C_3 and C_3^T are O(M^7); the lift additionally needs a dense C(M,2)^2 x C(M,2)^2 matvec (O(M^8)/16)."),
 dict(title="Reproduce", body="From the repo root with `.venv/bin/python`: `tools/visible_stage1.py`; `VIS_LEVELS=L tools/visible_checks.py`; `VIS_LEVELS=L tools/visible_sumrules.py`; `tools/visible_propagate.py {Gibbs,ground} {exact,F0P,rank3,vis,visnoT,f0HT} 200 0.02`; `tools/visible_theta.py 0.01 0.005`; `VIS_LEVELS=L [VIS_RCOND=r] tools/visible_jacobian.py Gibbs ground`; `VIS_SYSTEM=H3 tools/visible_extensivity.py` then `VIS_SYSTEM=H3+H ...`; `tools/visible_bench.py real|scale ...`; `tools/visible_report.py`. Logs in `results/visible_*.log` and `results/vislogs/`.")]
caveats = [
 "The primary deliverable (a better 200 a.u. spectrum from the new EOM) was not achieved: the new EOM has no 200 a.u. spectrum because it diverges; the sum-rule improvements are short-time statements only.",
 "No model reaches 200 a.u. from the kicked ground state without a positivity mechanism (F0+P stops at %.0f, rank 3 at %.0f a.u.), so ground-state spectra are compared on a 100 a.u. window (resolution 0.126 Ha) and the 100-200 a.u. dipole window is empty there." % (pf["t_end"], pr["t_end"]),
 "The exact Gibbs peaks found here are %s Ha (bath-free, 200 a.u. Hann window). The 0.819/0.447/0.543/0.631/0.952 quoted in the task are from the weak-bath fixed point of docs/STATE-2026-11-28.md, a different state." % "/".join("%.3f" % p[0] for p in G_["exact"]["peaks"]),
 "Cost and scaling targets are not met: only an O(M^8) reference implementation exists. A factorised evaluation that exploits lambda_3^vis = C_3^T(...) might be cheaper but was not built, and given the instability it was not worth building.",
 "The Theta round trips were run at dt = 0.01 and 0.005, not 0.004 and 0.002, and only for L = 1.",
 "N = 4 at M = 8 is a small system: lambda_4 is not small (|lambda_4| > |lambda_3| at the Gibbs state), and the comparison of dimensions (773 visible numbers vs 3136 for gamma_3) is least favourable to a pair-space variable at small M.",
 "The lift metric (packed Frobenius) and the Krylov generator D_3 are modelling choices; a different projector could change the stability. Only a truncated pseudo-inverse (rcond 0.03) was tried as a regularisation; it delays divergence to t = %s (L=1) and %s (L=3) a.u. at Gibbs but does not remove it." % (g(G_.get("vis_L1_rc03"), "t_end", "%.1f"), g(G_.get("vis_L3_rc03"), "t_end", "%.1f")),
 "Min-eigenvalue entries of diverged runs are the values just before the stop and mostly measure the blow-up; the 'first t with eig < -1e-3' column is the meaningful positivity number.",
 "The Jacobian is taken at the exact FCI state, which is not a fixed point of the (X, Phi) model (static |dPhi/dt| is nonzero), so its eigenvalues are local growth rates of the linearised flow there, not a fixed-point stability analysis; the model's own fixed point was not located.",
 "Extensivity screen fails (as it does for F0+P) through the min-norm operators delta_H and P_perp; the lift and the lambda_4 = 0 Phi equation are extensive to 1e-13 on additive input."]
json.dump(dict(headline=headline, figures=figures, tables=tables, metrics=metrics, method=method, caveats=caveats), open("%s/results.json" % OUT, "w"), indent=1, default=float)
print("\nHEADLINE\n" + headline)
