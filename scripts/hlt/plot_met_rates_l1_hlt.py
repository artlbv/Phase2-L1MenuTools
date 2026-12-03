"""MET rate vs threshold on the Spring24 minimum bias: L1 PUPPI MET / ML MET vs HLT type-1 PUPPI MET, from the json of
    rate_plots configs/V50nano/rate_plots/met_l1_hlt.yaml --version V50nano_170pre6HLTv2mu
Rates per object alone (no L1 seed for the HLT MET: the nano runs the HLT reconstruction in every event).
Second plot: vs the offline-equivalent threshold, i.e. the online threshold mapped with the MET scalings (gen MET at
which the object reaches 90% efficiency on tt, configs/V50nano/object_performance/met_l1_hlt_scalings.yaml).
    python3 scripts/hlt/plot_met_rates_l1_hlt.py
"""
import yaml
import json

import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np

hep.style.use("CMS")
VER = "V50nano_170pre6HLTv2mu"
D = f"outputs/{VER}/object_performance/rates"
EV_HZ = 31038e3 / 1998400            # one minimum-bias event in Hz (1 event = 15.5 Hz)
STYLE = {"L1puppiMET:default": ("L1 PUPPI MET", "#3f90da", "o"),
         "L1puppiMLMET:default": ("L1 PUPPI ML MET", "#ffa90e", "s"),
         "hltPFPuppiMET:default": ("HLT PUPPI MET (type-1)", "#832db6", "D"),
         "hltPFPuppiMETRaw:default": ("HLT PUPPI MET (raw)", "#a96b59", "^")}

SCAL = "outputs/V50nano_170pre6HLTv2offFull/object_performance/scalings"
d = json.load(open(f"{D}/{VER}_Online_METRatesL1HLT.json"))


def scaling(key):
    sc = yaml.safe_load(open(f"{SCAL}/{key}:inclusive.yaml"))
    return sc["slope"], sc["offset"]


def plot(offline):
  fig, ax = plt.subplots(figsize=(11, 10))
  for key, (lab, col, mk) in STYLE.items():
    x, y = np.array(d[key]["x_values"]), np.array(d[key]["y_values"])
    if offline:
        a, b = scaling(key)
        x = a * x + b
        lab = f"{lab} ({a:.2f} x + {b:.0f})"
    n = np.round(y * 1e3 / EV_HZ)
    err = np.sqrt(np.maximum(n, 1)) * EV_HZ / 1e3 * (n > 0)
    m = y > 0
    ax.errorbar(x[m], y[m], yerr=err[m], color=col, marker=mk, ms=6, lw=1.5, label=lab)
  ax.axhline(EV_HZ / 1e3, ls=":", c="grey", lw=1)
  ax.text(495, EV_HZ / 1e3 * 1.15, "1 event", ha="right", fontsize=14, color="grey")
  ax.set_yscale("log")
  ax.set_xlabel(r"Offline-equivalent $p_T^{miss}$ threshold (90% on tt, gen) [GeV]" if offline else r"Online $p_T^{miss}$ threshold [GeV]")
  ax.set_ylabel("Rate [kHz]")
  ax.set_xlim(50, 500)
  ax.set_ylim(5e-3, 1e5)
  ax.legend(frameon=False, fontsize=18)
  ax.text(0.97, 0.70, "Spring24 minimum bias, 200 PU\n2.0M events, rate of each object alone", transform=ax.transAxes,
        ha="right", va="top", fontsize=15)
  hep.cms.label(ax=ax, llabel="Phase-2 Simulation", rlabel="", com=14)
  for ext in ("png", "pdf"):
    fig.savefig(f"{D}/{VER}_MET_rates_L1_HLT{'_offline' if offline else ''}.{ext}", bbox_inches="tight")


plot(False)
plot(True)
for key in STYLE:
    x, y = np.array(d[key]["x_values"]), np.array(d[key]["y_values"])
    print(f"{key:24s}", "  ".join(f"{t:.0f}: {y[x == t][0]:.3g} kHz" for t in (80, 100, 120, 140, 200)))
print("offline-equivalent:")
for key in STYLE:
    x, y = np.array(d[key]["x_values"]), np.array(d[key]["y_values"])
    a, b = scaling(key)
    xo = a * x + b
    m = y > 0
    lr = lambda t: 10 ** np.interp(t, xo[m], np.log10(y[m]))
    th = lambda r: np.interp(np.log10(r), np.log10(y[m])[::-1], xo[m][::-1])
    print(f"{key:24s}", "  ".join(f"@{t}: {lr(t):.3g} kHz" for t in (150, 200, 250)),
          " | thr @10 kHz", f"{th(10):.0f}", " @1 kHz", f"{th(1):.0f}")
