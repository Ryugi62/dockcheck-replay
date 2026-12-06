#!/usr/bin/env python3
"""SPEC §9 v0.6: glycol_openset(질의 1064 nm FT)과 같은 시험을 Zenodo 3614035 LF-785(785 nm 분산형, WinSpec SPE) 질의로 다시 잰다.
규칙·SNR·흔들림·회수는 glycol_openset.run과 같다(함수 재사용). 기준 4종은 그대로 Banerjee 2025 Fig.2(830 nm) 숫자화.
SPE 읽기: 4100바이트 머리 · xdim@42 · 자료형@108(1=int32) · nm 다항식 차수@3101 · 계수 6×double@3263 · 레이저 nm@3311.
"""
import hashlib, json, os, struct, sys, zipfile
import numpy as np
from scipy.signal import find_peaks

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import glycol_sep as gs
import glycol_openset as go

ZIP = os.path.join(gs.DATA, "zenodo3614035/LF-785.zip")
MEMBERS = {
    "PG_FT": "LF-785/4_Monomeric polyols/25_alpha_propylene_glycol_PSM_LF-785.SPE",   # 키 이름은 go.run과 맞춤(= 785 기준 PG)
    "PG_supplier2": "LF-785/4_Monomeric polyols/26_beta_propylene_glycol_Scharlau_LF-785.SPE",
    "sorbitol(solid)": "LF-785/4_Monomeric polyols/29_D-sorbitol_Sigma_LF-785.SPE",
    "PEG400": "LF-785/9_Polymers/64_polyethylene_glycol_400_BDH_LF-785.SPE",
}
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "openset_785_result.json")


def read_spe(b):
    xdim = struct.unpack("<H", b[42:44])[0]
    dt = struct.unpack("<h", b[108:110])[0]
    fmt = {0: "<f4", 1: "<i4", 2: "<i2", 3: "<u2"}[dt]
    size = np.dtype(fmt).itemsize
    y = np.frombuffer(b[4100:4100 + size * xdim], dtype=fmt).astype(float)
    order = b[3101]
    coef = struct.unpack("<6d", b[3263:3311])
    laser = struct.unpack("<d", b[3311:3319])[0]
    px = np.arange(xdim)
    lam = sum(c * px ** i for i, c in enumerate(coef[:order + 1]))
    shift = 1e7 / laser - 1e7 / lam
    o = np.argsort(shift)
    return shift[o], y[o], laser


def band_only(v, deg=3, iters=50):
    """반복 다항식 하한 맞춤으로 넓은 배경(785 자료는 신호의 ~99%)을 뺀다 — 띠만 남김."""
    b = v.copy()
    for _ in range(iters):
        p = np.polyval(np.polyfit(gs.G, b, deg), gs.G)
        b = np.minimum(b, p)
    return v - p, float(p.mean() / v.mean()), float((v - p).max() / p.mean())


def load_all(strip=False):
    z = zipfile.ZipFile(ZIP)
    bg = {}
    out, lasers = {}, set()
    for k, m in MEMBERS.items():
        x, y, laser = read_spe(z.read(m))
        lasers.add(round(laser, 2))
        v = np.interp(gs.G, x, y)
        if strip:
            v, frac, pk = band_only(v)
            bg[k] = {"background_fraction": round(frac, 3), "peak_over_background": round(pk, 3)}
        v = v - np.percentile(v, 2)
        v = gs.broaden(v / v.max())
        out[k] = v / v.max()
    assert len(lasers) == 1
    return (out, lasers.pop(), bg) if strip else (out, lasers.pop())


def bands(x, y):
    m = (x > 705) & (x < 1595)
    v = y[m] - np.percentile(y[m], 2)
    pk, _ = find_peaks(v, prominence=v.max() * 0.15)
    got = [float(x[m][i]) for i in pk]
    return [round(min(got, key=lambda g: abs(g - t)), 1) for t in (803, 840, 924, 1460)]


def _go(Q):
    orig = go.ft_on_grid
    go.ft_on_grid = lambda name: Q[name]          # 질의만 785로 바꾸고 나머지는 같은 코드
    try:
        return go.run()
    finally:
        go.ft_on_grid = orig


def run():
    Q, laser = load_all()
    r = _go(Q)
    Qb, _, bg = load_all(strip=True)
    b = _go(Qb)
    r["band_only"] = {"why": "785 raw spectra are ~99% broad background (bands 3-13% above it); raw pass could ride on background shape, so the claim number is this band-only run",
                      "background": bg,
                      "transfer": {k.replace("PG_FT", "PG_785"): v for k, v in b["transfer"].items()},
                      "openset": b["openset"],
                      "snr_note": "SNR is per strongest band after background removal; with this instrument's background, shot-noise band SNR ~ (peak/background)*sqrt(N)"}
    r["queries"] = "Zenodo 3614035 LF-785 (785 nm dispersive, WinSpec SPE)"
    r["transfer"] = {k.replace("PG_FT", "PG_785"): v for k, v in r["transfer"].items()}
    x, y, _ = read_spe(zipfile.ZipFile(ZIP).read(MEMBERS["PG_FT"]))
    r["laser_nm"] = laser
    r["pg785_bands"] = bands(x, y)
    r["input_sha256"] = hashlib.sha256(open(ZIP, "rb").read()).hexdigest()
    r["members"] = MEMBERS
    r["compare_ft_1064"] = "glycol_openset_result.json (same rule, same seed)"
    r["limits"] = ["signal-share mixing of normalised spectra, not w/w (solid vs liquid, raw counts cannot bridge)",
                   "sorbitol spectrum is the solid powder, not the 70% syrup solution",
                   "queries from a 785 nm dispersive instrument, references from an 830 nm SORS figure - 785 is not Blaise 808",
                   "no glass-vial background"]
    return r


if __name__ == "__main__":
    r = run()
    json.dump(r, open(OUT, "w"), indent=1, ensure_ascii=False)
    print(json.dumps(r["transfer"], ensure_ascii=False), r["pg785_bands"])
    for k, v in r["openset"].items():
        print(k, v["th_share"], v["th_resid"], v["false_alarm_R2"])
        for x, d in v["detect"].items():
            print("  ", x, {f: e["R2"] for f, e in d.items()})
