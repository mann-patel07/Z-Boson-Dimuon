"""Line-shape study of the Z mass fit. Added after the first version (see UPGRADE_PLAN.md).

Fits the nominal events with a Breit-Wigner x Crystal Ball signal (a low-mass tail) and with a momentum scale
correction from the J/psi fit. These fits do not replace the nominal result. Writes results/lineshape_study.csv,
results/lineshape_study.json and Images/lineshape.png.
"""
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

import config
import dimuon

ROOT = Path(__file__).resolve().parent


def fit_row(fit_id, data, kind, a, b, cb_n=None):
    kwargs = {"cb_n": cb_n} if cb_n is not None else {}
    model = dimuon.build_model(kind, a, b, len(data), **kwargs)
    res = dimuon.fit_unbinned(data, model, do_minos=True)
    gof = dimuon.goodness_of_fit(data, model, res, config.Z_BIN_WIDTH)
    mn = res["minos"] or {"lower": float("nan"), "upper": float("nan")}
    diff = res["mass"] - config.PDG_MZ
    row = {"id": fit_id, "events": int(len(data)), "mass": res["mass"], "stat_error": res["mass_err"],
           "minos_lower": mn["lower"], "minos_upper": mn["upper"], "sigma": res["values"]["sigma"],
           "beta": res["values"].get("beta", ""), "valid": res["valid"], "at_limit": res["at_limit"],
           "at_limit_params": " ".join(res["at_limit_params"]),
           "chi2": gof["chi2"], "ndof": gof["ndof"], "gof_p": gof["p_value"],
           "diff_from_pdg": diff, "diff_in_stat_errors": diff / res["mass_err"]}
    return row, model, res


def plot(m, fits, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    a, b = config.Z_RANGE
    edges = np.arange(a, b + 0.5 * config.Z_BIN_WIDTH, config.Z_BIN_WIDTH)
    centres = 0.5 * (edges[1:] + edges[:-1])
    counts, _ = np.histogram(m, bins=edges)
    fig, (ax, rx) = plt.subplots(2, 1, figsize=(7, 6), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
    ax.errorbar(centres, counts, yerr=np.sqrt(np.maximum(counts, 1)), fmt="k.", ms=3, label="data")
    for label, (model, res), color in fits:
        es, eb = dimuon.bin_expected(model, res["values"], edges)
        exp = es + eb
        ax.plot(centres, exp, color=color, label=label)
        rx.plot(centres, (counts - exp) / np.sqrt(exp), color=color, marker=".", ms=3, lw=0.8)
    ax.set_ylabel("Events per 0.5 GeV")
    ax.legend()
    rx.axhline(0, color="black", lw=0.8)
    rx.set_xlabel("Dimuon invariant mass (GeV)")
    rx.set_ylabel("(data - model) / sqrt(model)")
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def main():
    t0 = time.time()
    raw = pd.read_csv(ROOT / config.DATA_FILE)
    df = dimuon.add_recomputed_mass(raw)
    sel = dimuon.z_selection(df)
    m = df.loc[sel, "mass"].to_numpy()
    a, b = config.Z_RANGE
    jpsi = json.loads((ROOT / "results/jpsi_fit.json").read_text())
    J = jpsi["crystal_ball"]["values"]["mean"]
    k = config.PDG_MJPSI / J
    ms = m * k
    ms = ms[(ms >= a) & (ms < b)]
    plan = [("nominal_voigt", m, "z_fixed_width", None),
            ("bw_cb_n3", m, "z_bw_cb", 3.0),
            ("bw_cb_n1p5", m, "z_bw_cb", 1.5),
            ("bw_cb_n10", m, "z_bw_cb", 10.0),
            ("voigt_scaled", ms, "z_fixed_width", None),
            ("bw_cb_n3_scaled", ms, "z_bw_cb", 3.0)]
    rows, kept = [], {}
    for fit_id, data, kind, cb_n in plan:
        row, model, res = fit_row(fit_id, data, kind, a, b, cb_n)
        rows.append(row)
        kept[fit_id] = (model, res)
        print(f"{fit_id:16s} mass {row['mass']:.4f} +- {row['stat_error']:.4f}  diff {row['diff_from_pdg']:+.4f}  "
              f"chi2/ndof {row['chi2']:.1f}/{row['ndof']}  p {row['gof_p']:.4f}  valid {row['valid']}", flush=True)
    nominal = json.loads((ROOT / "results/z_fit_nominal.json").read_text())
    if abs(rows[0]["mass"] - nominal["mass"]) > 1e-6:
        raise SystemExit("nominal_voigt does not reproduce results/z_fit_nominal.json")
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "results/lineshape_study.csv", index=False)
    elapsed = time.time() - t0
    payload = {"k": k, "jpsi_mean_used": J, "run_time_seconds": elapsed, "fits": rows}
    (ROOT / "results/lineshape_study.json").write_text(json.dumps(payload, indent=2))
    plot(m, [("Voigt (nominal)", kept["nominal_voigt"], "tab:blue"),
             ("Breit-Wigner x Crystal Ball, n = 3", kept["bw_cb_n3"], "tab:red")], ROOT / "Images/lineshape.png")
    print("k = %.6f" % k)
    print("run time %.1f s" % elapsed)


if __name__ == "__main__":
    main()
