#!/usr/bin/env python3
"""
HCRTR1 평가셋의 **활성 라벨을 검증된 결합체로 바꾼다.**

## 왜 바꾸는가

`library_eval.jsonl` 의 활성 140개는 TDC HTS 히트다. 12-17 에 BindingDB
(UniProt O43613) 의 실측 결합체 1,435종과 대조하니 **140개 중 어느 것도
최대 Tanimoto 0.37 을 넘지 않았다**(중앙값 0.246, 0.4 이상 0개). 승인된
오렉신 길항제 3종은 BindingDB 에 Tanimoto 1.0 으로 들어 있으므로 DB 누락이
아니다. 즉 그 평가셋이 재던 것은 "오렉신1 결합체를 찾아내는 능력"이 아니라
"이 HTS 의 히트를 찾아내는 능력"이었다.

Curieus GNINA 로 같은 203종 틀에서 활성 라벨만 바꿔 재채점하니 CNN 재채점
AUC 가 0.631 → 0.806 으로 올랐다(Vina 에너지는 0.627 → 0.667 로 거의 그대로).
그래서 **게이트 판정의 근거부터 바꾼다.**

## 이 스크립트가 막는 것

1. **분자량 교란.** 검증 결합체는 체계적으로 크다(중앙값 454.6 Da 대 decoy
   358.4). 그대로 쓰면 단백질을 보지 않고 분자량만 세는 베이스라인이 AUC
   0.8 을 낸다. 그래서 **decoy 를 활성에 맞춰 뽑는다** — 활성 1종당 `--k`
   개를, 분자량 ±`--mw-tol` Da · 회전결합 ±`--rotb-tol` 안에서.
2. **교란 2 — 후보/decoy 순환.** 평가셋 decoy 를 평가셋·스크리닝셋 양쪽
   실측 비활성 풀에서 뽑으므로, 남은 풀로 스크리닝셋을 **다시 가른다.**
   겹치면 중단한다.
3. **교차 라벨 누수.** 실측 비활성 풀에 검증 결합체와 같거나 매우 닮은 것이
   있으면 decoy 에서 뺀다(정규화 SMILES 일치 + Tanimoto `--leak-cap` 이상).

## 활성 비율

원본 평가셋이 2.80% 였다. 기본값 120 활성 x 34 decoy = 4,200행 2.857% 로
EF 천장을 맞춰 12-12 숫자와 나란히 놓을 수 있게 한다.

## 출처와 라이선스

`exp/HCRTR1/bindingdb_O43613_verified.jsonl` 은 BindingDB (CC BY 3.0) 에서
UniProt O43613 에 Ki/IC50 가 측정된 저분자를 받아 만든 것이다. 질의는 100 nM
상한이었으나 서버가 종류당 1,000행에서 잘라 돌려주어 **실제로는 20 nM 이하의
가장 센 것만 들어 있다** — 전체 100 nM 이하 집합이 아니다.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path


def load(path: Path) -> list[dict]:
    return [json.loads(l) for l in path.read_text().splitlines() if l.strip()]


def write(path: Path, rows: list[dict]) -> str:
    text = "\n".join(json.dumps(r, ensure_ascii=False) for r in rows) + "\n"
    path.write_text(text)
    return hashlib.sha256(text.encode()).hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gene", default="HCRTR1")
    ap.add_argument("--verified", default=None, help="검증 결합체 jsonl")
    ap.add_argument("--weak", default=None,
                    help="같은 타깃에서 약하게 측정된 화합물 jsonl. 주면 이것만 decoy 로 쓴다")
    ap.add_argument("--fill-hts", action="store_true",
                    help="--weak 가 모자랄 때 TDC HTS 실측 비활성으로 채운다. "
                         "채우면 누수 감사의 최대유사도 베이스라인이 다시 올라간다")
    ap.add_argument("--n-actives", type=int, default=200,
                    help="상한. 짝을 채운 활성만 들어가므로 실제로는 더 적다")
    ap.add_argument("--active-max-sim", type=float, default=0.45,
                    help="활성끼리 이 Tanimoto 이상으로 닮지 않게 고른다. 0 이면 끈다")
    ap.add_argument("--k", type=int, default=6, help="활성 1종당 decoy 수")
    ap.add_argument("--mw-tol", type=float, default=25.0)
    ap.add_argument("--rotb-tol", type=int, default=1)
    ap.add_argument("--leak-cap", type=float, default=None,
                    help="이 Tanimoto 이상으로 검증 결합체를 닮은 decoy 는 뺀다. "
                         "기본값은 --weak 면 1.01(동일 구조만), 아니면 0.6")
    ap.add_argument("--screen-n", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=1023)
    args = ap.parse_args()

    # 실측으로 약한 화합물에는 유사도 상한을 걸지 않는다. 라벨이 추정이 아니라
    # 측정이므로, 센 것과 닮았는데 약한 화합물(활성 절벽)이야말로 가장 쓸모 있는
    # decoy 다. 상한을 걸면 그 상한이 활성과 decoy 사이에 간격을 만든다.
    if args.leak_cap is None:
        args.leak_cap = 1.01 if args.weak else 0.6

    import numpy as np
    from rdkit import Chem, DataStructs, RDLogger
    from rdkit.Chem import rdFingerprintGenerator
    RDLogger.DisableLog("rdApp.*")

    d = Path(f"exp/{args.gene}")
    verified = load(Path(args.verified or d / f"bindingdb_O43613_verified.jsonl"))
    old_eval = load(d / "library_eval.jsonl")
    old_screen = load(d / "library_screen.jsonl")
    hts_pool = [r for r in old_eval + old_screen if r["label"] == "decoy"]
    extra_act = [r for r in old_eval + old_screen if r["label"] != "decoy"]
    # decoy 는 활성과 **같은 공간**에서 와야 한다. 활성이 BindingDB 검증 결합체
    # (제약사 medchem 시리즈)이고 decoy 가 무관한 HTS 면, 단백질도 도킹도 없이
    # "다른 활성과 닮았나" 만 보는 최대유사도 베이스라인이 둘을 갈라낸다 —
    # 12-24 에 그렇게 만들어 보니 AUC 0.91 로 게이트를 3/3 통과했다.
    # 같은 오렉신1 어세이에서 약하게 나온 화합물을 쓰면 그 트릭이 통하지 않는다.
    if args.weak:
        weak = load(Path(args.weak))
        pool = weak + (hts_pool if args.fill_hts else [])
        print(f"    decoy 풀: 같은 타깃 약한 화합물 {len(weak):,}"
              + (f" + HTS 실측 비활성 {len(hts_pool):,}" if args.fill_hts else ""))
    else:
        pool = hts_pool
    print(f"[1] 검증 결합체 {len(verified):,} · 실측 비활성 풀 {len(pool):,} · "
          f"HTS 히트 {len(extra_act):,}")

    print(f"[2] 교차 라벨 누수 제거 (일치 + Tanimoto >= {args.leak_cap})")
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    def fp(smi):
        m = Chem.MolFromSmiles(smi)
        return None if m is None else gen.GetFingerprint(m)
    vfps = [f for f in (fp(r["smiles"]) for r in verified) if f is not None]
    vsmi = {r["smiles"] for r in verified}
    kept, dropped_exact, dropped_sim, unparseable = [], 0, 0, 0
    for r in pool:
        if r["smiles"] in vsmi:
            dropped_exact += 1
            continue
        f = fp(r["smiles"])
        if f is None:                     # 이 rdkit 으로 안 읽히면 쓰지 않는다
            unparseable += 1
            continue
        if max(DataStructs.BulkTanimotoSimilarity(f, vfps)) >= args.leak_cap:
            dropped_sim += 1
            continue
        kept.append(r)
    pool = kept
    print(f"    일치로 뺀 것 {dropped_exact} · 닮아서 뺀 것 {dropped_sim} · "
          f"안 읽히는 것 {unparseable} · 남은 풀 {len(pool):,}")

    # 검증 결합체는 medchem 시리즈라 서로 닮았다. 그대로 쓰면 `leakage_audit.py`
    # 의 최대유사도 베이스라인이 AUC 0.98 로 게이트를 3/3 통과한다 — 단백질도
    # 도킹도 없이 "다른 활성과 닮았나" 만으로. 구 평가셋(활성 자기유사도 중위
    # 0.311)과 같은 수준으로 내리려면 활성을 먼저 솎아야 한다.
    cand_idx = list(sorted(range(len(verified)), key=lambda i: -verified[i]["mw"]))
    if args.active_max_sim > 0:
        gen4 = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=4096)
        keep, kept_fp = [], []
        for i in cand_idx:
            m = Chem.MolFromSmiles(verified[i]["smiles"])
            if m is None:
                continue
            f4 = gen4.GetFingerprint(m)
            if kept_fp and max(DataStructs.BulkTanimotoSimilarity(f4, kept_fp)) >= args.active_max_sim:
                continue
            keep.append(i)
            kept_fp.append(f4)
        print(f"[2b] 활성 다양성 필터 (ECFP4 Tanimoto < {args.active_max_sim}): "
              f"{len(verified):,} -> {len(keep)}")
        cand_idx = keep

    print(f"[3] 활성 {args.n_actives} x decoy {args.k} 를 물성 맞춰 뽑는다")
    rng = np.random.default_rng(args.seed)
    # 큰 활성부터 짝지어야 한다 — decoy 풀의 위쪽 꼬리가 얇아서, 작은 것부터
    # 쓰면 큰 활성이 짝을 못 찾고 선택이 작은 쪽으로 쏠린다.
    order = cand_idx
    used: set[int] = set()
    acts: list[dict] = []
    decs: list[dict] = []
    for i in order:
        if len(acts) >= args.n_actives:
            break
        a = verified[i]
        cand = [j for j, x in enumerate(pool) if j not in used
                and abs(x["mw"] - a["mw"]) <= args.mw_tol
                and abs(x["rotb"] - a["rotb"]) <= args.rotb_tol]
        # 허용 범위 안에서만 뽑으면 모자라다. decoy 풀은 위쪽 꼬리가 얇아서
        # 큰 활성의 짝이 아래쪽에 쏠리고, 그러면 분자량만 세는 베이스라인이
        # 다시 0.6 쪽으로 올라간다. **활성보다 큰 것과 작은 것을 반씩** 뽑는다.
        half = args.k // 2
        hi = [j for j in cand if pool[j]["mw"] >= a["mw"]]
        lo = [j for j in cand if pool[j]["mw"] < a["mw"]]
        if len(hi) < half or len(lo) < args.k - half:
            continue                      # 짝을 못 채우면 그 활성은 쓰지 않는다
        chosen = ([int(j) for j in rng.choice(hi, half, replace=False)]
                  + [int(j) for j in rng.choice(lo, args.k - half, replace=False)])
        used.update(chosen)
        acts.append(a)
        decs.extend(pool[j] for j in chosen)
    if len(acts) < args.n_actives:
        print(f"    [!] 활성 {args.n_actives}개를 못 채웠다 — {len(acts)}개에서 멈춘다")

    ev = acts + decs
    rng.shuffle(ev)

    print("[4] 물성 단독 베이스라인 — 이 숫자가 0.5 에서 멀면 해석할 수 없다")
    y = np.array([1 if r["label"] == "known_active" else 0 for r in ev])
    def auc(v):
        from scipy import stats
        rk = stats.rankdata(v); n1 = y.sum(); n0 = len(y) - n1
        return (rk[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
    prop = {k: round(float(auc(np.array([r[k] for r in ev], float))), 4)
            for k in ("mw", "rotb")}
    for k, v in prop.items():
        print(f"    {k} 단독 AUC {v}")

    print("[5] 스크리닝셋을 남은 풀로 다시 가른다")
    rest = [x for j, x in enumerate(pool) if j not in used]
    sc = extra_act + rest[:max(0, args.screen_n - len(extra_act))]
    rng.shuffle(sc)
    overlap = {r["smiles"] for r in ev} & {r["smiles"] for r in sc}
    if overlap:
        print(f"    [!] 평가셋과 스크리닝셋이 {len(overlap)}개 겹친다 — 중단한다")
        return 1
    print(f"    겹침 0개 확인 — 스크리닝셋 {len(sc):,}")

    h_ev = write(d / "library_eval_verified.jsonl", ev)
    h_sc = write(d / "library_screen_verified.jsonl", sc)
    stats = {
        "gene": args.gene, "seed": args.seed,
        "source": ("BindingDB O43613 (CC BY 3.0) 활성 + "
                   + ("ChEMBL CHEMBL5113 약한 화합물 decoy" if args.weak else "TDC HTS 비활성 decoy")),
        "weak_file": args.weak,
        "n_verified_available": len(verified),
        "decoy_pool_after_leak_filter": len(pool),
        "dropped_exact_match": dropped_exact, "dropped_similar": dropped_sim,
        "dropped_unparseable": unparseable,
        "leak_cap": args.leak_cap,
        "matching": {"k": args.k, "mw_tol": args.mw_tol, "rotb_tol": args.rotb_tol},
        "property_only_auc": prop,
        "eval": {"n_total": len(ev), "n_active": len(acts),
                 "active_fraction": round(len(acts) / len(ev), 5),
                 "sha256": h_ev, "file": "library_eval_verified.jsonl"},
        "screen": {"n_total": len(sc), "sha256": h_sc,
                   "file": "library_screen_verified.jsonl"},
        "disjoint_verified": True,
    }
    (d / "library_stats_verified.json").write_text(
        json.dumps(stats, ensure_ascii=False, indent=2) + "\n")
    print(f"[6] 평가셋 {len(ev):,} (활성 {len(acts)}, {len(acts)/len(ev):.3%}) 썼다")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
