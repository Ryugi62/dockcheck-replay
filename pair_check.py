#!/usr/bin/env python3
"""SPEC §12 v0.9 (2026-12-06): 카드 C 「분광 성적서」 — 같은 드럼을 출하 때 한 번, 입고 때 한 번 스캔해 한 쌍을 비교한다.
판정자 열린 결함 r1C-1(공급사 쪽 바꿔치기)·r1C-2(DEG·EG 숫자)·r1C-3(두 기기 차)을 공개 자료로 잰다.

입력: Zenodo 3614035 LF-785(785 nm 분산형) 띠만 스펙트럼 — PG 공급사 A(PSM)·B(Scharlau)·소르비톨(고체)·PEG400
      (openset_785.load_all(strip=True) 그대로) · DEG·EG = Banerjee 2025 Fig.2(830 nm) 숫자화(glycol_sep.digitize).
쌍 통계: 입고 스캔 q를 출하 스캔 s로 설명 — 이동(−6~6 cm-1, 0.5)·감도 기울기·2차 배경을 맞춘 뒤 잔차(σ=3 평활) 최대값의 최솟값.
문턱: 같은 기기·깨끗한 쌍 300개로 오경보 5% 맞춤 → 따로 뽑은 300쌍으로 오경보 측정(같은 표본 자기 맞춤 금지).
라이브러리 대조(통념): 공급사 B 깨끗한 기준으로 문턱을 맞춘 라이브러리에 공급사 A 정상 PG를 넣었을 때 오경보.
공급사 이력 층(r1C-1 대책): 구매사가 등록 때 실험실 확인한 공급사 A 로트 3스캔 평균을 이력 기준으로 두고 출하 스캔도 이 기준과 비교.
한계: 혼합 = 정규화 스펙트럼 신호 몫(w/w 아님) · DEG·EG는 다른 기기(830 nm) 그림 숫자화 · 로트 간 변동 자료 없음(공급사 A 한 스펙트럼) ·
      Blaise 실기 아님 · 드럼 벽(HDPE) 투과 미반영(시료 채취 바이알 가정).
사용: python3 pair_check.py → pair_check_result.json
"""
import json, os, sys
import numpy as np
from scipy.ndimage import gaussian_filter1d

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import glycol_sep as gs
import openset_785 as o7

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "pair_check_result.json")
G, K, BASE = gs.G, gs.K, gs.BASE
SHIFTS = np.arange(-6.0, 6.01, 0.5)
FRACS = (0.05, 0.10, 0.25)
DEVICE_GAP = [(1.0, 0.0), (2.0, 0.0), (4.0, 0.0), (0.0, 0.1), (0.0, -0.1), (2.0, 0.1)]
SEED = 20261206


def spectra():
    Q, _, _ = o7.load_all(strip=True)
    D = gs.digitize()
    S = {"PG_A": Q["PG_FT"], "PG_B": Q["PG_supplier2"], "sorbitol(solid)": Q["sorbitol(solid)"], "PEG400": Q["PEG400"]}
    for n in ("DEG", "EG"):
        v = gs.broaden(D[n]); v = v - np.percentile(v, 2)
        S[n] = v / v.max()
    return S


def device(y, offset=0.0, tilt=0.0):
    return np.interp(G, G + offset, y) * (1.0 + tilt * K)


def scan(y, snr, rng, offset=0.0, tilt=0.0):
    return gs.noisy(device(y, offset, tilt), snr, rng)


def stat(q, s, align=True):
    best = np.inf
    for sh in (SHIFTS if align else (0.0,)):
        ss = np.interp(G, G + sh, s)
        cols = [ss, K * ss] if align else [ss]
        A = np.vstack(cols + list(BASE)).T
        c, *_ = np.linalg.lstsq(A, q, rcond=None)
        r = float(np.abs(gaussian_filter1d(q - A @ c, 3)).max())
        best = min(best, r)
    return best


def mix(a, x, f):
    return (1 - f) * a + f * x


def rate(vals, th):
    return round(float(np.mean(np.array(vals) > th)), 3)


def run(trials=1000, seed=SEED):
    S = spectra()
    rng = np.random.default_rng(seed)
    A = S["PG_A"]
    out = {}
    for snr in (30, 10):
        pair = lambda drum_s, drum_r, off=0.0, tilt=0.0, align=True: stat(scan(drum_r, snr, rng, off, tilt), scan(drum_s, snr, rng), align)
        th = float(np.quantile([pair(A, A) for _ in range(trials)], 0.95))
        th_raw = float(np.quantile([pair(A, A, align=False) for _ in range(trials)], 0.95))
        row = {"threshold": round(th, 4), "threshold_raw": round(th_raw, 4),
               "same_device_false_alarm": rate([pair(A, A) for _ in range(trials)], th)}
        row["device_gap"] = [{"offset_cm1": o, "tilt": t,
                              "false_alarm_raw": rate([pair(A, A, o, t, False) for _ in range(trials)], th_raw),
                              "false_alarm_aligned": rate([pair(A, A, o, t) for _ in range(trials)], th)}
                             for o, t in DEVICE_GAP]
        X = ("DEG", "EG", "sorbitol(solid)", "PEG400")
        row["transit_swap_detect"] = {x: {f"{int(f*100)}%": rate([pair(A, mix(A, S[x], f)) for _ in range(trials)], th) for f in FRACS} for x in X}
        row["transit_swap_detect_device_gap_2cm1"] = {x: {f"{int(f*100)}%": rate([pair(A, mix(A, S[x], f), 2.0) for _ in range(trials)], th) for f in FRACS} for x in X}
        # 통념: 표준 라이브러리 — 공급사 B 기준으로 문턱을 맞추고 공급사 A 정상 드럼을 넣는다
        B = S["PG_B"]
        th_lib = float(np.quantile([stat(scan(B, snr, rng), B) for _ in range(trials)], 0.95))
        row["library_other_supplier"] = {"threshold": round(th_lib, 4),
                                         "false_alarm_supplier_A_normal": rate([stat(scan(A, snr, rng), B) for _ in range(trials)], th_lib),
                                         "false_alarm_supplier_B_normal": rate([stat(scan(B, snr, rng), B) for _ in range(trials)], th_lib)}
        # r1C-1 공급사 쪽 바꿔치기: 출하 때 이미 섞임 → 쌍은 일치
        hist = lambda: np.mean([scan(A, snr, rng) for _ in range(3)], axis=0)
        th_h = float(np.quantile([stat(scan(A, snr, rng), hist()) for _ in range(trials)], 0.95))
        so = {"pair_only": {}, "with_history": {}}
        for x in X:
            so["pair_only"][x] = {f"{int(f*100)}%": rate([pair(mix(A, S[x], f), mix(A, S[x], f)) for _ in range(trials)], th) for f in FRACS}
            so["with_history"][x] = {f"{int(f*100)}%": rate([stat(scan(mix(A, S[x], f), snr, rng), hist()) for _ in range(trials)], th_h) for f in FRACS}
        so["history_threshold"] = round(th_h, 4)
        so["history_false_alarm"] = rate([stat(scan(A, snr, rng), hist()) for _ in range(trials)], th_h)
        both = [(pair(A, A) > th) or (stat(scan(A, snr, rng), hist()) > th_h) for _ in range(trials)]
        so["two_layer_false_alarm"] = round(float(np.mean(both)), 3)
        row["supplier_origin_swap"] = so
        out[f"snr{snr}"] = row
    s30 = out["snr30"]
    gap2 = next(r for r in s30["device_gap"] if r["offset_cm1"] == 2.0 and r["tilt"] == 0.0)
    pre = [  # 사전 등록 2026-12-06 17:40 (test_pair_check.py 머리) — 값을 보고 바꾸지 않는다
        ("same_device_false_alarm_snr30", s30["same_device_false_alarm"], "<=", 0.08),
        ("aligned_false_alarm_offset2_snr30", gap2["false_alarm_aligned"], "<=", 0.10),
        ("transit_DEG25_detect_snr30", s30["transit_swap_detect"]["DEG"]["25%"], ">=", 0.90),
        ("transit_EG25_detect_snr30", s30["transit_swap_detect"]["EG"]["25%"], ">=", 0.90),
        ("history_sorbitol25_detect_snr30", s30["supplier_origin_swap"]["with_history"]["sorbitol(solid)"]["25%"], ">=", 0.90),
        ("pair_fa_below_library_fa_snr30", s30["same_device_false_alarm"] - s30["library_other_supplier"]["false_alarm_supplier_A_normal"], "<=", 0.0),
    ]
    cond = {n: {"value": v, "op": op, "threshold": t, "pass": (v <= t) if op == "<=" else (v >= t)} for n, v, op, t in pre}
    return {"spec": "projects/blaise-xtech-2026/SPEC.md §12 v0.9", "seed": seed, "trials": trials,
            "input_sha256": o7.hashlib.sha256(open(o7.ZIP, "rb").read()).hexdigest(),
            "pair": out, "conditions": cond,
            "limits": ["signal-share mixing of normalised spectra, not w/w",
                       "DEG/EG are digitised from an 830 nm SORS figure (other instrument), PG/sorbitol/PEG from 785 nm dispersive",
                       "one spectrum per supplier - no lot-to-lot variation data",
                       "device gap simulated as wavenumber offset + linear response tilt, not measured on two Blaise units",
                       "drum wall (HDPE) not modelled - assumes a sampled vial",
                       "not Blaise hardware"]}


if __name__ == "__main__":
    r = run()
    json.dump(r, open(OUT, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(json.dumps(r["conditions"], ensure_ascii=False, indent=1))
    for k, v in r["pair"].items():
        print(k, "FA", v["same_device_false_alarm"], "lib", v["library_other_supplier"])
        print("  gap", [(g["offset_cm1"], g["tilt"], g["false_alarm_raw"], g["false_alarm_aligned"]) for g in v["device_gap"]])
        print("  transit", v["transit_swap_detect"])
        print("  transit@2cm", v["transit_swap_detect_device_gap_2cm1"])
        so = v["supplier_origin_swap"]
        print("  origin pair", so["pair_only"]); print("  origin hist", so["with_history"], so["history_false_alarm"], so["two_layer_false_alarm"])
