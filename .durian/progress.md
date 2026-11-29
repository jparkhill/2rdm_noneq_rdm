# agt_6838725f99fe progress
## Done (all committed at 4a7477c and pushed to origin main over HTTPS)
- Stage 1, (X, Phi) library with L levels + tangent term, rate checks, sum rules (L=1..3), 200 a.u. runs (baselines,
  new EOM, ablations, regularised variants), Theta round trips (L=1), Jacobian stability, extensivity screen, cost bench.
- docs/VISIBLE-CUMULANT.md; addendum in docs/STATE-2026-11-28.md; report in artifacts/agt_6838725f99fe/report/.
## Outcome
- Negative for the spectrum: new EOM diverges at 32.3 a.u. (Gibbs) / 26.1 a.u. (ground). Positive at short time (M_3).
## Not done
- Theta round trip at dt 0.004/0.002 and for L>1; fixed point of the (X, Phi) model; sub-M^8 factorised Phi equation.
## Resume / rebuild the report
- .venv/bin/python tools/visible_report.py (reads results/visible_*.json|npz|log; npz are gitignored and must be regenerated
  with tools/visible_propagate.py if missing).
