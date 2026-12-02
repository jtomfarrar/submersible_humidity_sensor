"""Plot RBR dry/wet bulb and tank CTD temperature for the 2026-11-27 lab experiment.

Top panel: whole experiment with dunk intervals shaded.
Bottom row: one zoomed panel per dunk (IN-2 min to OUT+30 min).
"""
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
from pyrsktools import RSK

REPO = Path(__file__).resolve().parents[1]
DATA = REPO / "data" / "20261127Lab"
RSK_PATH = DATA / "RBR" / "233860_20261127_2123.rsk"
CTD_PATH = DATA / "CTD" / "20261127_CTD-Tank"
OUT = REPO / "img" / "Lab20261127" / "timeseries_20261127.png"

DAY = "2026-11-27"
DUNKS = [("14:58", "15:00"), ("15:32", "15:36"), ("16:16", "16:21"),
         ("17:00", "17:03"), ("17:40", "17:44"), ("18:19", "18:21")]
DUNKS = [(np.datetime64(f"{DAY}T{a}"), np.datetime64(f"{DAY}T{b}")) for a, b in DUNKS]
COLORS = {"dry": "tab:red", "wet": "tab:blue", "tank": "tab:green"}


def load_rsk(path):
    r = RSK(str(path))
    r.open()
    r.readdata()
    print([c.longName for c in r.channels])
    d = r.data
    out = {"t": d["timestamp"].astype("datetime64[ms]"),
           "dry": d["temperature"], "wet": d["temperature1"]}
    r.close()
    return out


def load_tank(path):
    pat = re.compile(r"\[(?P<t>[0-9\-]+ [0-9:.]+)\]\s+"
                     r"(?P<p>[-0-9.]+),\s+(?P<T>[-0-9.]+),\s+(?P<C>[-0-9.]+)")
    rows = []
    with path.open() as f:
        for line in f:
            m = pat.match(line)
            if m:
                rows.append((np.datetime64(m["t"].replace(" ", "T"), "ms"), float(m["T"])))
    t = np.array([r[0] for r in rows])
    T = np.array([r[1] for r in rows])
    _, inv, cnt = np.unique(t, return_inverse=True, return_counts=True)
    keep = cnt[inv] == 1  # drop buffer-flush duplicated timestamps
    i = np.argsort(t[keep])
    return {"t": t[keep][i], "T_C": T[keep][i]}


def plot_series(ax, rbr, tank, label=True):
    ax.plot(rbr["t"], rbr["dry"], color=COLORS["dry"], lw=0.8, label="dry bulb" if label else None)
    ax.plot(rbr["t"], rbr["wet"], color=COLORS["wet"], lw=0.8, label="wet bulb" if label else None)
    ax.plot(tank["t"], tank["T_C"], color=COLORS["tank"], lw=0.8, label="tank T" if label else None)
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))


def window(d, t0, t1):
    m = (d["t"] >= t0) & (d["t"] <= t1)
    return {k: v[m] for k, v in d.items()}


rbr = load_rsk(RSK_PATH)
tank = load_tank(CTD_PATH)

fig, axd = plt.subplot_mosaic([["top"] * 6, [f"d{i}" for i in range(6)]],
                              figsize=(14, 8), layout="constrained",
                              height_ratios=[1.3, 1])
ax = axd["top"]
plot_series(ax, rbr, tank)
for i, (t_in, t_out) in enumerate(DUNKS):
    ax.axvspan(t_in, t_out, color="0.8", alpha=0.6, lw=0)
    ax.text(t_in, 1.01, str(i + 1), transform=ax.get_xaxis_transform(), fontsize=8)
ax.text(0.01, 0.03, "Dunk 1: T2 faced wind, T1 in lee\nDunks 2-6: both perpendicular to wind",
        transform=ax.transAxes, fontsize=8, va="bottom")
ax.set_ylabel("T (°C)")
ax.set_title(f"Lab {DAY} (UTC)")
ax.legend(loc="upper right", fontsize=8)

for i, (t_in, t_out) in enumerate(DUNKS):
    ax = axd[f"d{i}"]
    t0, t1 = t_in - np.timedelta64(2, "m"), t_out + np.timedelta64(30, "m")
    r, k = window(rbr, t0, t1), window(tank, t0, t1)
    plot_series(ax, r, k, label=False)
    ax.axvspan(t_in, t_out, color="0.8", alpha=0.6, lw=0)
    ax.set_xlim(t0, t1)
    vals = np.concatenate([r["dry"], r["wet"], k["T_C"]])
    vals = vals[np.isfinite(vals)]
    if vals.size:
        pad = 0.05 * np.ptp(vals) + 0.05
        ax.set_ylim(vals.min() - pad, vals.max() + pad)
    ax.xaxis.set_major_locator(mdates.MinuteLocator(byminute=range(0, 60, 15)))
    ax.tick_params(labelsize=7)
    ax.set_title(f"Dunk {i + 1}", fontsize=9)
axd["d0"].set_ylabel("T (°C)")

OUT.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT, dpi=150)
print(f"saved {OUT}")
