#!/usr/bin/env python3
"""SPEC (경량, 개선 사이클 C2): 카드 A v3 판정자 지적 「물리 방법이 새롭지 않다·라이브러리 밖 물질·830 nm 한 장비 자료」를 잰다.
입력: 기준 4종 = glycol_sep.digitize() (Banerjee 2025 Fig.2, Agilent Resolve 830 nm) ·
      다른 장비 질의 = Zenodo 3614035 FT-Raman(1064 nm) SPC — alpha PG(PSM), 'beta propylene glycol'(Scharlau — 띠 804·841·924·1084·1138·1460이 alpha와 같아 1,3-propanediol이 아니라 공급사 2의 1,2-PG로 판정, 2026-11-25), D-sorbitol, PEG 400.
측정 (1) 장비 간 기준 이전: FT-Raman PG를 7 cm-1로 넓혀 Resolve 기준 4종과 대조 → PG로 맞는 비율(SNR 30·10, 잡음·±3 cm-1 흔들림).
     (2) 라이브러리 밖 대체물: PG 라벨 드럼에 X(라이브러리에 없음)를 신호 몫 f로 섞음 → 규칙 R1(남의 몫 > 문턱)만 vs
         R2(R1 또는 비음수 분해 잔차 최대값 > 문턱), 문턱은 순수 PG(FT-Raman PG, 다른 장비) 질의의 오경보 5%로 맞춤.
성공 조건: (1) ≥95% PG 일치 (2) R2가 f=25%에서 ≥90% 검출하는 대체물 수 (3) 공급사 2의 진짜 PG를 섞어도(100% 포함) 경보율 ≤10%(오경보 대조).
한계: 혼합은 정규화 스펙트럼 선형 합(신호 몫, w/w 아님) · 소르비톨은 고체 분말 스펙트럼(시럽용 70% 용액 아님) · 유리병 배경 미반영.
"""
import json, os, struct, sys
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import nnls

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import glycol_sep as gs

ZD = os.path.join(gs.DATA, "zenodo3614035/ftspc/FT-Raman_spc")
FILES = {
    "PG_FT": "4_Monomeric polyols/25_alpha_propylene_glycol_PSM_FT-Raman.spc",
    "PG_supplier2": "4_Monomeric polyols/26_beta_propylene_glycol_Scharlau_FT-Raman.spc",
    "sorbitol(solid)": "4_Monomeric polyols/29_D-sorbitol_Sigma_FT-Raman.spc",
    "PEG400": "9_Polymers/64_polyethylene_glycol_400_BDH_FT-Raman.spc",
}
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "glycol_openset_result.json")
G = gs.G


def read_spc(path):
    b = open(path, "rb").read()
    n = struct.unpack("<i", b[4:8])[0]
    f0, f1 = struct.unpack("<dd", b[8:24])
    assert struct.unpack("b", b[3:4])[0] == -128, "float32 Y expected"
    y = np.frombuffer(b[544:544 + 4 * n], dtype="<f4").astype(float)
    x = np.linspace(f0, f1, n)
    o = np.argsort(x)
    return x[o], y[o]


def ft_on_grid(name):
    x, y = read_spc(os.path.join(ZD, FILES[name]))
    v = np.interp(G, x, y)
    v = v - np.percentile(v, 2)
    v = gs.broaden(v / v.max())
    return v / v.max()


def fit(q, R):
    A = np.vstack([R, gs.BASE, -gs.BASE]).T
    c, _ = nnls(A, q)
    k = len(R)
    sh = c[:k] / c[:k].sum() if c[:k].sum() > 0 else c[:k]
    resid = q - A @ c
    return sh, float(np.abs(gaussian_filter1d(resid, 3)).max())


def run(seed=20261125, trials=300):
    D = gs.digitize()
    R = np.array([gs.broaden(D[n]) for n in gs.NAMES])
    R = R / R.max(axis=1, keepdims=True)
    U = np.array([gs.unit(r) for r in R])
    Q = {n: ft_on_grid(n) for n in FILES}
    rng = np.random.default_rng(seed)
    li = gs.NAMES.index("PG")
    res = {"refs": "Resolve 830 nm digitized (4)", "queries": "Zenodo 3614035 FT-Raman 1064 nm", "transfer": {}, "openset": {}}
    cos_clean = {n: round(float(U @ gs.unit(Q["PG_FT"]))[i] if False else float((U @ gs.unit(Q["PG_FT"]))[i]), 3) for i, n in enumerate(gs.NAMES)}
    res["transfer"]["PG_FT_cosine_to_refs"] = cos_clean
    res["transfer"]["n_per_snr"] = trials
    for snr in (30, 10):
        hits = [int(np.argmax(U @ gs.unit(gs.noisy(Q["PG_FT"], snr, rng)))) == li for _ in range(trials)]
        res["transfer"][f"snr{snr}_PG_FT_matched_PG"] = round(float(np.mean(hits)), 3)
    for snr in (30, 10):
        null = [fit(gs.noisy(Q["PG_FT"], snr, rng), R) for _ in range(trials)]
        th_s = float(np.quantile([1 - s[li] for s, _ in null], 0.95))
        th_r = float(np.quantile([r for _, r in null], 0.975))
        fa2 = float(np.mean([(1 - s[li] > th_s) or (r > th_r) for s, r in null]))
        row = {"th_share": round(th_s, 4), "th_resid": round(th_r, 4), "false_alarm_R1": 0.05, "false_alarm_R2": round(fa2, 3), "detect": {}}
        for x in ("PG_supplier2", "sorbitol(solid)", "PEG400"):
            row["detect"][x] = {}
            for f in (0.05, 0.10, 0.25, 0.50, 1.0):
                mix = (1 - f) * Q["PG_FT"] + f * Q[x]
                out = [fit(gs.noisy(mix, snr, rng), R) for _ in range(trials)]
                r1 = np.mean([1 - s[li] > th_s for s, _ in out])
                r2 = np.mean([(1 - s[li] > th_s) or (r > th_r) for s, r in out])
                row["detect"][x][f"{int(f*100)}%"] = {"R1": round(float(r1), 3), "R2": round(float(r2), 3)}
        res["openset"][f"snr{snr}"] = row
    res["limits"] = ["signal-share mixing of normalised spectra, not w/w", "sorbitol spectrum is the solid powder, not the 70% syrup solution",
                     "queries from a 1064 nm FT instrument, references from an 830 nm SORS figure - two non-Blaise devices", "no glass-vial background"]
    return res


if __name__ == "__main__":
    r = run()
    json.dump(r, open(OUT, "w"), indent=1, ensure_ascii=False)
    print(json.dumps(r["transfer"], ensure_ascii=False))
    for k, v in r["openset"].items():
        print(k, v["th_share"], v["th_resid"], v["false_alarm_R2"])
        for x, d in v["detect"].items():
            print("  ", x, {f: (e["R1"], e["R2"]) for f, e in d.items()})
