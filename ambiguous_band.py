#!/usr/bin/env python3
"""SPEC §16 v0.13 (2026-12-06): 카드 F 「모르면 묻기」 핵심 전제 — 경보 안 된 섞인 드럼이 「애매」 구간에 모이는가.
입고 스캔을 공급사 이력(검증 로트 3스캔 평균)과 비교하는 pair_check 이력 층 통계를 그대로 쓰고 3상태로 나눈다:
  alarm(> 깨끗한 95% 분위) · ambiguous(깨끗한 (95−예산)% ~ 95% 분위) · pass.
예산 = 깨끗한 드럼 중 실험실로 보내는 몫(10%·20%). 문턱은 맞춤 표본, 측정은 따로 뽑은 표본.
비교 기준: 같은 예산의 무작위 실험실 송부는 놓친 스캔을 예산 비율만큼만 잡는다.
한계: pair_check와 같음(신호 몫·830 nm 숫자화 DEG/EG·로트 변동 없음·Blaise 실기 아님·드럼 벽 미반영).
사용: python3 ambiguous_band.py → ambiguous_band_result.json
"""
import json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pair_check as pc

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ambiguous_band_result.json")
X = ("DEG", "EG", "sorbitol(solid)", "PEG400")
FRACS = (0.05, 0.10, 0.25)
BUDGETS = (10, 20)
SEED = 20261206


def _split(vals, hi, lo):
    v = np.asarray(vals)
    a = float(np.mean(v > hi)); m = float(np.mean((v > lo) & (v <= hi)))
    return {"alarm": round(a, 3), "ambiguous": round(m, 3), "pass": round(1 - a - m, 3)}


def verdict(band):
    out = {}
    for b in BUDGETS:
        elig = win = 0
        for snr in ("snr30", "snr10"):
            for x in X:
                for c in band[snr][str(b)]["mixed"][x].values():
                    miss = c["ambiguous"] + c["pass"]
                    if miss >= 0.10:
                        elig += 1
                        if c["ambiguous"] / miss >= 2 * b / 100:
                            win += 1
        out[str(b)] = {"eligible": elig, "beats_random_2x": win, "supported": elig > 0 and win * 2 >= elig}
    return out


def run(trials=1000, seed=SEED):
    S = pc.spectra()
    rng = np.random.default_rng(seed)
    A = S["PG_A"]
    band = {}
    for snr in (30, 10):
        hist = lambda: np.mean([pc.scan(A, snr, rng) for _ in range(3)], axis=0)
        st = lambda y: pc.stat(pc.scan(y, snr, rng), hist())
        fit = [st(A) for _ in range(trials)]          # 문턱 맞춤 표본
        hi = float(np.quantile(fit, 0.95))
        clean = [st(A) for _ in range(trials)]        # 따로 뽑은 측정 표본
        mixed_raw = {x: {f"{int(f*100)}%": [st(pc.mix(A, S[x], f)) for _ in range(trials)] for f in FRACS} for x in X}
        rows = {}
        for b in BUDGETS:
            lo = float(np.quantile(fit, (95 - b) / 100))
            c = _split(clean, hi, lo)
            rows[str(b)] = {"threshold_alarm": round(hi, 4), "threshold_ambiguous": round(lo, 4),
                            "clean_alarm": c["alarm"], "clean_ambiguous": c["ambiguous"],
                            "mixed": {x: {k: _split(v, hi, lo) for k, v in mixed_raw[x].items()} for x in X}}
        band[f"snr{snr}"] = rows
    return {"spec": "projects/blaise-xtech-2026/SPEC.md §16 v0.13", "seed": seed, "trials": trials,
            "band": band, "verdict": verdict(band),
            "limits": ["same layer and limits as pair_check.py (history layer, buyer's Blaise only)",
                       "signal-share mixing, not w/w", "DEG/EG digitised from 830 nm figure",
                       "no lot-to-lot variation", "not Blaise hardware"]}


if __name__ == "__main__":
    r = run()
    json.dump(r, open(OUT, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(json.dumps(r["verdict"], ensure_ascii=False))
    for snr, rows in r["band"].items():
        for b, row in rows.items():
            print(snr, "budget", b, "clean amb", row["clean_ambiguous"], "clean alarm", row["clean_alarm"])
            for x, cells in row["mixed"].items():
                print("   ", x, {k: (c["alarm"], c["ambiguous"], c["pass"]) for k, c in cells.items()})
