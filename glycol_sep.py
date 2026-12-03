#!/usr/bin/env python3
"""SPEC (경량, 1문단): 카드 A 한계 ④ 「EG·DEG가 PG와 7 cm-1에서 갈리나 — 미실측」을 공개 실측 스펙트럼으로 잰다.
입력 = Banerjee 2025 (J Pharm Biomed Anal, PMC7618519, Europe PMC supplementaryFiles) Fig. 2의 순수 DEG·EG·glycerol·PG 스펙트럼
(Agilent Resolve 휴대 SORS, 830 nm, 700-1600 cm-1)을 색으로 숫자화한 것. 처리 = 1 cm-1 격자 → 7 cm-1 FWHM 가우시안 넓힘
(Blaise 사양) → ±3 cm-1 파수 흔들림 + 가우시안 잡음(SNR 30·10, 최강 띠 기준).
성공 조건(숫자): (1) 네 물질 신원 판별 정확도 ≥95%(SNR 10) (2) PG 라벨 드럼에 EG/DEG 신호 몫 f를 섞었을 때, 순수 PG 오경보 ≤5%로
문턱을 맞춘 규칙의 검출률이 몇 %에서 ≥95%가 되는지(=스왑 하한) 숫자로 낸다.
한계(결과 파일에 같이 적는다): 그림 숫자화(픽셀 ≈1.2 cm-1), 원 장비 분해능 미공개라 7 cm-1보다 거칠 수 있음(=보수적),
혼합은 정규화 스펙트럼의 선형 합(신호 몫)이지 w/w가 아니다(라만 단면적 차이 미보정), 유리병 배경·형광·808 vs 830 nm 차이 미반영.
"""
import json, os, sys
import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import nnls

DATA = os.environ.get("BLAISE_DATA") or os.path.expanduser("~/jarvis/handoff/drop/blaise-xtech/data")  # 원자료 위치는 여기 한 곳(SPEC §8)
FIG = os.path.join(DATA, "pmc7618519/supp/EMS211587-f002.jpg")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "glycol_sep_result.json")
# 눈금 라벨 중심(px): 700→47.5, 900→213, 1300→545.5, 1500→711.5 → 0.83 px per cm-1
X0, PXPC = 47.5, (711.5 - 47.5) / 800.0
G = np.arange(705.0, 1596.0, 1.0)
# 선 중심색(RGB)과 세로 창(px) — 그림에서 표본 추출(glycol_sep.py 머리 주석 참조)
TRACES = {
    "DEG": ((165, 165, 165), (12, 120)),
    "EG": ((240, 123, 44), (40, 165)),
    "glycerol": ((141, 161, 213), (120, 245)),
    "PG": ((64, 112, 197), (160, 300)),
}
NAMES = list(TRACES)


def digitize(path=FIG):
    im = np.array(Image.open(path).convert("RGB")).astype(float)
    out = {}
    for name, (rgb, (y0, y1)) in TRACES.items():
        sub = im[y0:y1]
        d = np.sqrt(((sub - np.array(rgb)) ** 2).sum(axis=2))
        xs, ys = [], []
        for x in range(48, 794):
            hit = np.where(d[:, x] < 28)[0]
            if len(hit):
                xs.append(x); ys.append(y0 + hit.mean())
        wn = 700 + (np.array(xs) - X0) / PXPC
        y = -np.array(ys)
        y = np.interp(G, wn, y)
        y = y - np.percentile(y, 2)
        out[name] = y / y.max()
        out[name + "_coverage"] = len(xs) / (794 - 48)
    return out


def peaks(y, k=4):
    idx = [i for i in range(2, len(y) - 2) if y[i] == y[i - 2:i + 3].max() and y[i] > 0.25]
    idx = sorted(idx, key=lambda i: -y[i])[:k]
    return sorted((float(G[i]), round(float(y[i]), 2)) for i in idx)


def broaden(y, fwhm=7.0):
    return gaussian_filter1d(y, fwhm / 2.3548)


def noisy(y, snr, rng, shift_max=3.0):
    s = rng.uniform(-shift_max, shift_max)
    ys = np.interp(G, G + s, y)
    return ys + rng.normal(0, 1.0 / snr, len(G))


def unit(v):
    v = v - v.mean(); return v / np.linalg.norm(v)


K = np.linspace(-1, 1, len(G))
BASE = np.vstack([np.ones_like(K), K, K ** 2])


def shares(q, R):
    A = np.vstack([R, BASE, -BASE]).T
    c, _ = nnls(A, q)
    c = c[:len(R)]
    return c / c.sum() if c.sum() > 0 else c


def run(seed=20261125, trials=300):
    D = digitize()
    R = np.array([broaden(D[n]) for n in NAMES])
    res = {"source": "Banerjee 2025 PMC7618519 Fig.2 (Agilent Resolve SORS 830 nm), digitized", "coverage": {n: round(D[n + "_coverage"], 3) for n in NAMES},
           "top_peaks_cm1": {n: peaks(R[i]) for i, n in enumerate(NAMES)}, "identity": {}, "swap": {}}
    # 가장 센 띠끼리 간격
    top = {n: max(res["top_peaks_cm1"][n], key=lambda p: p[1])[0] for n in NAMES}
    res["strongest_band_cm1"] = top
    res["gap_vs_PG_cm1"] = {n: round(abs(top[n] - top["PG"]), 1) for n in NAMES if n != "PG"}
    rng = np.random.default_rng(seed)
    U = np.array([unit(r) for r in R])
    for snr in (30, 10):
        ok = 0; n = 0; conf = {a: {b: 0 for b in NAMES} for a in NAMES}
        for i, a in enumerate(NAMES):
            for _ in range(trials):
                j = int(np.argmax(U @ unit(noisy(R[i], snr, rng))))
                conf[a][NAMES[j]] += 1; ok += (j == i); n += 1
        res["identity"][f"snr{snr}"] = {"accuracy": round(ok / n, 4), "n": n, "confusion": conf}
    for label in ("PG", "glycerol"):
        li = NAMES.index(label)
        for snr in (30, 10):
            null = [1 - shares(noisy(R[li], snr, rng), R)[li] for _ in range(trials)]
            th = float(np.quantile(null, 0.95))
            row = {"threshold_foreign_share": round(th, 4), "false_alarm_pure": round(float(np.mean(np.array(null) > th)), 3), "detect": {}}
            for cont in ("EG", "DEG"):
                ci = NAMES.index(cont); row["detect"][cont] = {}
                for f in (0.01, 0.02, 0.05, 0.10, 0.25, 0.50, 1.0):
                    mix = (1 - f) * R[li] + f * R[ci]
                    det = [1 - shares(noisy(mix, snr, rng), R)[li] > th for _ in range(trials)]
                    row["detect"][cont][f"{int(f*100)}%"] = round(float(np.mean(det)), 3)
            res["swap"][f"{label}_snr{snr}"] = row
    res["limits"] = ["figure digitization (~1.2 cm-1 per px), one spectrum per compound",
                     "source instrument resolution not stated; 7 cm-1 broadening applied on top (conservative)",
                     "mixing = linear sum of max-normalized spectra (signal share), not w/w; Raman cross-section not corrected",
                     "no glass-vial background, fluorescence or 808 vs 830 nm difference modelled",
                     "the paper's own PLS LOD on the device: ~0.5% in neat PG, ~1% in neat glycerol (abstract)"]
    return res


if __name__ == "__main__":
    r = run()
    json.dump(r, open(OUT, "w"), indent=1, ensure_ascii=False)
    print(json.dumps({k: r[k] for k in ("coverage", "strongest_band_cm1", "gap_vs_PG_cm1", "top_peaks_cm1")}, ensure_ascii=False))
    print({k: v["accuracy"] for k, v in r["identity"].items()})
    for k, v in r["swap"].items():
        print(k, v["threshold_foreign_share"], v["false_alarm_pure"], v["detect"])
