#!/usr/bin/env python3
"""SPEC (경량, 1문단): 레드팀 ③ 「808 nm에서 붕규산 유리 발광(880 nm ≈ 라만 이동 1,012 cm-1)이 맞춤 창 한가운데」를 숫자로 잰다.
입력 = glycol_sep.py의 숫자화 PG·EG·DEG·glycerol 기준(830 nm SORS 그림, 7 cm-1 넓힘). 유리 발광 = 중심 1,012 cm-1·FWHM 600 cm-1
가우시안(880 nm 띠 폭 ≈45 nm 가정), 세기 = PG 최강 띠의 0.5·1·3배. 잡음 = 산탄 근사 σ_i = (1/SNR)·sqrt(y_i/peak_PG) (배경 산탄 포함).
규칙 3가지: (a) 유리 항 없이 맞춤 (b) 빈 바이알 스펙트럼(정확한 모양)을 성분으로 함께 맞춤 (c) 빈 바이알 모양이 어긋남(중심 +40 cm-1, 폭 ×1.15).
문턱 = 순수 PG(같은 유리 배경) 오경보 5%. 성공 조건: 표가 나온다(숫자를 미리 정하지 않는다). 한계: 유리 띠 모양은 가정, 실측 빈 바이알 아님.
"""
import json, os, sys
import numpy as np
from scipy.optimize import lsq_linear
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import glycol_sep as gs
OUT = os.path.join(HERE, "glass_bg_result.json")
C0, FW = 1012.0, 600.0


def glass(c=C0, fw=FW):
    return np.exp(-0.5 * ((gs.G - c) / (fw / 2.3548)) ** 2)


def noisy_shot(y, snr, rng):
    s = rng.uniform(-3, 3)
    ys = np.interp(gs.G, gs.G + s, y)
    return ys + rng.normal(0, 1.0, len(gs.G)) * np.sqrt(np.clip(ys, 1e-3, None)) / snr


def share_pg(q, R, extra):
    """non-negative components (refs + optional glass), free quadratic baseline — bounded least squares."""
    comps = [R] + ([extra[None, :]] if extra is not None else [])
    C = np.vstack(comps)
    A = np.vstack([C, gs.BASE]).T
    lo = np.r_[np.zeros(len(C)), -np.inf * np.ones(len(gs.BASE))]
    c = lsq_linear(A, q, bounds=(lo, np.inf), method="bvls").x[:len(R)]
    return c[gs.NAMES.index("PG")] / c.sum() if c.sum() > 0 else 0.0


def run(seed=20261125, trials=300):
    D = gs.digitize()
    R = np.array([gs.broaden(D[n]) for n in gs.NAMES])
    pg, eg = R[gs.NAMES.index("PG")], R[gs.NAMES.index("EG")]
    rng = np.random.default_rng(seed)
    res = {"glass_center_cm1": int(C0), "glass_fwhm_cm1": FW, "n_per_cell": trials, "PG_snr10": {}}
    modes = {"no_glass_term": None, "glass_term": glass(), "glass_term_misfit": glass(C0 + 40, FW * 1.15)}
    for amp in (0.5, 1, 3):
        key = f"{amp:g}"; res["PG_snr10"][key] = {}
        bg = amp * glass()
        for m, extra in modes.items():
            null = [1 - share_pg(noisy_shot(pg + bg, 10, rng), R, extra) for _ in range(trials)]
            th = float(np.quantile(null, 0.95))
            row = {"threshold": round(th, 4), "false_alarm_pure": round(float(np.mean(np.array(null) > th)), 3), "detect_EG": {}}
            for f in (0.05, 0.10, 0.25):
                mix = (1 - f) * pg + f * eg + bg
                row["detect_EG"][f"{int(f*100)}%"] = round(float(np.mean([1 - share_pg(noisy_shot(mix, 10, rng), R, extra) > th for _ in range(trials)])), 3)
            res["PG_snr10"][key][m] = row
    res["limits"] = ["glass band shape assumed (Gaussian 1012 cm-1, FWHM 600), not a measured empty vial",
                     "shot noise only; no detector dark/read noise", "same digitised 830 nm references as glycol_sep"]
    return res


if __name__ == "__main__":
    r = run(); json.dump(r, open(OUT, "w"), indent=1)
    for a, d in r["PG_snr10"].items():
        for m, row in d.items():
            print(a, m, row["false_alarm_pure"], row["detect_EG"])
