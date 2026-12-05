"""Plot RBR dry/wet bulb, tank CTD T, and WXT air T / wet bulb for the 2026-12-02 lab experiment.

Top panel: experiment window with dunk intervals shaded.
Bottom rows: one zoomed panel per dunk (IN-2 min to OUT+30 min).
"""
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pyrsktools import RSK

sys.path.insert(0, str(Path(__file__).parent))
from decode_wxt520_sd import decode_wxt520
from thermo import qs, Twet

REPO = Path(__file__).resolve().parents[1]
DATA = REPO / "data" / "20261202Lab"
RSK_PATH = DATA / "RBR" / "233860_20261204_1804.rsk"
CTD_PATH = DATA / "TANK_CTD" / "20261202_CTD-Tank"
WXT_PATH = DATA / "WXT" / "ASWXT204.DAT"
OUT = REPO / "img" / "Lab20261202" / "timeseries_20261202.png"

DAY = "2026-12-02"
T0, T1 = np.datetime64(f"{DAY}T12:10"), np.datetime64(f"{DAY}T20:15")
DUNKS = [("12:17", "12:19"), ("12:52", "12:55"), ("13:27", "13:30"), ("14:01", "14:04"),
         ("14:37", "14:40"), ("15:11", "15:14"), ("15:46", "15:50"), ("16:57", "16:59"),
         ("18:47", "18:50"), ("20:05", "20:07")]
DUNKS = [(np.datetime64(f"{DAY}T{a}"), np.datetime64(f"{DAY}T{b}")) for a, b in DUNKS]
COLORS = {"dry": "tab:red", "wet": "tab:blue", "tank": "tab:green"}


def window(d, t0, t1):
    m = (d["t"] >= t0) & (d["t"] <= t1)
    return {k: v[m] for k, v in d.items()}


def load_rsk(path):
    r = RSK(str(path))
    r.open()
    r.readdata()
    d = r.data
    out = {"t": d["timestamp"].astype("datetime64[ms]"),
           "dry": d["temperature"], "wet": d["temperature1"]}
    r.close()
    return window(out, T0, T1)


def load_tank(path):
    pat = re.compile(r"\[(?P<t>[0-9\-]+ [0-9:.]+)\]\s+"
                     r"(?P<p>[-0-9.]+),\s+(?P<T>[-0-9.]+),\s+(?P<C>[-0-9.]+)")
    rows = []
    with path.open() as f:
        for line in f:
            m = pat.match(line)
            if m:
                rows.append((m["t"], float(m["T"])))
    s = pd.DataFrame(rows, columns=["t", "T"])
    s["t"] = pd.to_datetime(s["t"])
    s = s[~s["t"].duplicated(keep=False)].sort_values("t")  # drop buffer-flush duplicates
    out = {"t": s["t"].values.astype("datetime64[ms]"), "T_C": s["T"].values}
    return window(out, T0, T1)


def load_wxt(path):
    df, _ = decode_wxt520(path)
    df = df.sort_index()
    if df.index.tz is not None:
        df.index = df.index.tz_convert("UTC").tz_localize(None)
    df = df.loc[pd.Timestamp(T0):pd.Timestamp(T1), ["atmp", "hrh", "bpr"]].astype(float)
    df["atmp"] = df["atmp"].where((df["atmp"] > -10) & (df["atmp"] < 45))
    df["hrh"] = df["hrh"].where((df["hrh"] > 1) & (df["hrh"] <= 100))
    df["bpr"] = df["bpr"].where((df["bpr"] > 900) & (df["bpr"] < 1100))
    print(f"WXT: {len(df)} samples in window, median interval "
          f"{df.index.to_series().diff().median()}")
    p = df["bpr"].values * 100
    qv = df["hrh"].values / 100 * qs(df["atmp"].values, p)
    ok = np.isfinite(df["atmp"].values) & np.isfinite(qv) & np.isfinite(p)
    tw = np.full(len(df), np.nan)
    tw[ok] = [Twet(T, q, pp) for T, q, pp in zip(df["atmp"].values[ok], qv[ok], p[ok])]
    return {"t": df.index.values.astype("datetime64[ms]"), "T": df["atmp"].values, "Tw": tw}


def plot_series(ax, rbr, tank, wxt, label=True):
    L = (lambda s: s) if label else (lambda s: None)
    ax.plot(rbr["t"], rbr["dry"], color=COLORS["dry"], lw=0.8, label=L("SHS dry bulb"))
    ax.plot(rbr["t"], rbr["wet"], color=COLORS["wet"], lw=0.8, label=L("SHS wet bulb"))
    ax.plot(tank["t"], tank["T_C"], color=COLORS["tank"], lw=0.8, label=L("tank T"))
    ax.plot(wxt["t"], wxt["T"], color=COLORS["dry"], ls="--", lw=1, alpha=0.7, label=L("WXT air T"))
    ax.plot(wxt["t"], wxt["Tw"], color=COLORS["wet"], ls="--", lw=1, alpha=0.7, label=L("WXT wet bulb"))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))


rbr = load_rsk(RSK_PATH)
tank = load_tank(CTD_PATH)
wxt = load_wxt(WXT_PATH)

# median SHS - WXT offsets, excluding dunk..OUT+30 min
w = pd.DataFrame({"T": wxt["T"], "Tw": wxt["Tw"]}, index=pd.DatetimeIndex(wxt["t"]))
s = pd.DataFrame({"dry": rbr["dry"], "wet": rbr["wet"]}, index=pd.DatetimeIndex(rbr["t"]))
m = pd.merge_asof(w.sort_index(), s.sort_index(), left_index=True, right_index=True,
                  direction="nearest", tolerance=pd.Timedelta("30s"))
for t_in, t_out in DUNKS:
    m = m[~((m.index >= t_in) & (m.index <= t_out + np.timedelta64(30, "m")))]
print(f"median SHS dry - WXT T  = {(m['dry'] - m['T']).median():.3f} °C (n={m['dry'].sub(m['T']).count()})")
print(f"median SHS wet - WXT Tw = {(m['wet'] - m['Tw']).median():.3f} °C (n={m['wet'].sub(m['Tw']).count()})")

# per-dunk table: WXT interpolated onto RBR times
tr = rbr["t"].astype("datetime64[ms]").astype(float)
tx = wxt["t"].astype("datetime64[ms]").astype(float)
okx = np.isfinite(wxt["T"]) & np.isfinite(wxt["Tw"])
wT = np.interp(tr, tx[okx], wxt["T"][okx])
wTw = np.interp(tr, tx[okx], wxt["Tw"][okx])
TOL = 0.1  # °C, dry-bulb recovery tolerance
rows = []
for i, (t_in, t_out) in enumerate(DUNKS):
    t_end = min(t_out + np.timedelta64(60, "m"),
                DUNKS[i + 1][0] if i + 1 < len(DUNKS) else T1)
    pre = (rbr["t"] >= t_in - np.timedelta64(5, "m")) & (rbr["t"] < t_in)
    off = np.median(rbr["dry"][pre] - wT[pre])  # pre-dunk dry - WXT T offset
    post = np.flatnonzero((rbr["t"] >= t_out) & (rbr["t"] <= t_end))
    j = post[np.argmin(rbr["wet"][post])]
    back = post[np.abs(rbr["dry"][post] - wT[post] - off) <= TOL]
    rec = (rbr["t"][back[0]] - t_out) / np.timedelta64(1, "s") / 60 if back.size else np.nan
    rows.append({"dunk": i + 1, "out": str(t_out)[11:16],
                 "Tw_min": rbr["wet"][j], "WXT_Tw": wTw[j], "Tw_min-WXT": rbr["wet"][j] - wTw[j],
                 "t_Twmin_min": (rbr["t"][j] - t_out) / np.timedelta64(1, "s") / 60,
                 "dry_preoff": off, "dry_recov_min": rec})
tab = pd.DataFrame(rows).set_index("dunk")
print(f"\nPer-dunk (dry recovery = first time after OUT within {TOL} °C of WXT T + pre-dunk offset)")
print(tab.round(2).to_string())
tab.round(3).to_csv(REPO / f"data/{DAY.replace('-', '')}Lab/dunk_table_{DAY.replace('-', '')}.csv")

# sensitivity of qv and RH to a Tw error, at median WXT conditions (psychrometric
# relation consistent with thermo.Twet: Cp*(T - Tw) = Lv*(qs(Tw) - qv))
from thermo import Cp, Lv
Tm, Twm, pm = np.nanmedian(wxt["T"]), np.nanmedian(wxt["Tw"]), 101325.0
q_of = lambda Tw: qs(Tw, pm) - Cp / Lv(Tw) * (Tm - Tw)
dTw = 0.1
dq = q_of(Twm + dTw) - q_of(Twm)
print(f"\nAt T={Tm:.2f}, Tw={Twm:.2f} °C: qv={1e3*q_of(Twm):.2f} g/kg, RH={100*q_of(Twm)/qs(Tm, pm):.1f}%")
print(f"dTw={dTw} °C -> dqv={1e3*dq:.3f} g/kg, dRH={100*dq/qs(Tm, pm):.2f} %RH")

fig, axd = plt.subplot_mosaic([["top"] * 5, [f"d{i}" for i in range(5)],
                               [f"d{i}" for i in range(5, 10)]],
                              figsize=(16, 10), layout="constrained",
                              height_ratios=[1.3, 1, 1])
ax = axd["top"]
plot_series(ax, rbr, tank, wxt)
for i, (t_in, t_out) in enumerate(DUNKS):
    ax.axvspan(t_in, t_out, color="0.8", alpha=0.6, lw=0)
    ax.text(t_in, 1.01, str(i + 1), transform=ax.get_xaxis_transform(), fontsize=8)
ax.set_xlim(T0, T1)
ax.set_ylabel("T (°C)")
ax.set_title(f"Lab {DAY} (UTC)")
ax.legend(loc="upper right", fontsize=8, ncol=5)

for i, (t_in, t_out) in enumerate(DUNKS):
    ax = axd[f"d{i}"]
    t0, t1 = t_in - np.timedelta64(2, "m"), t_out + np.timedelta64(30, "m")
    r, k, x = window(rbr, t0, t1), window(tank, t0, t1), window(wxt, t0, t1)
    plot_series(ax, r, k, x, label=False)
    ax.axvspan(t_in, t_out, color="0.8", alpha=0.6, lw=0)
    ax.set_xlim(t0, t1)
    vals = np.concatenate([r["dry"], r["wet"], k["T_C"], x["T"], x["Tw"]])
    vals = vals[np.isfinite(vals)]
    if vals.size:
        pad = 0.05 * np.ptp(vals) + 0.05
        ax.set_ylim(vals.min() - pad, vals.max() + pad)
    ax.xaxis.set_major_locator(mdates.MinuteLocator(byminute=range(0, 60, 15)))
    ax.tick_params(labelsize=7)
    ax.set_title(f"Dunk {i + 1}", fontsize=9)
axd["d0"].set_ylabel("T (°C)")
axd["d5"].set_ylabel("T (°C)")

OUT.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT, dpi=150)
print(f"saved {OUT}")
