#!/usr/bin/env python3
"""ChEMBL 한 타깃에서 활성과 decoy 를 **둘 다** 뽑아 평가 라이브러리를 만든다.

왜 한 타깃에서 양쪽을 다 뽑는가 (2026-12-24 실측):
활성을 검증 결합체로 바꾸고 decoy 를 다른 출처(무관한 HTS)에 두면, 단백질도
구조도 도킹도 없이 "활성끼리 닮았다"만 세는 기억 베이스라인이 게이트를
AUC 0.906~0.981 로 통과한다. 두 라벨이 서로 다른 화학공간에서 왔기 때문이다.
같은 어세이의 약한 화합물로 decoy 를 바꾸면 0.5103 으로 내려간다.

규칙 셋을 지킨다.
 1. decoy 는 **실측 비활성**이다. 추정 decoy 를 쓰지 않는다.
 2. 분자량 교란을 막으려 활성 1종마다 **큰 decoy 와 작은 decoy 를 반씩** 뽑는다.
    한쪽으로만 뽑으면 분자량 단독 AUC 가 0.6 으로 돌아온다.
 3. **실측 비활성에는 활성과의 유사도 상한을 걸지 않는다.** 라벨이 측정이므로
    센 것과 닮았는데 약한 화합물(활성 절벽)이야말로 가장 쓸모 있는 decoy 이고,
    상한을 걸면 그 상한이 두 라벨 사이에 인위적 간격을 만든다.

사용 예:
  python scripts/build_library_chembl.py --gene CFD --target CHEMBL2176771 \
      --out-dir exp/CFD
  # 이미 받아 둔 활성 덤프로 (컨테이너에서는 ChEMBL 직접 조회가 막힌다)
  python scripts/build_library_chembl.py --gene CFD --target CHEMBL2176771 \
      --activities acts_CFD.jsonl --out-dir exp/CFD
"""
from __future__ import annotations

import argparse
import collections
import hashlib
import json
import math
import random
import sys
import time
from pathlib import Path

BASE = "https://www.ebi.ac.uk/chembl/api/data"
TYPES = ("Ki", "IC50", "Kd")


def fetch_activities(target: str, page: int = 500, cap: int = 20000) -> list[dict]:
    """ChEMBL REST 에서 활성 전수를 받는다. Actions 에서만 된다 (컨테이너는 프록시 차단)."""
    import requests

    rows: list[dict] = []
    for stype in TYPES:
        off = 0
        while True:
            q = {"target_chembl_id": target, "standard_type": stype,
                 "limit": page, "offset": off}
            for attempt in range(4):
                try:
                    r = requests.get(f"{BASE}/activity.json", params=q, timeout=120)
                    r.raise_for_status()
                    d = r.json()
                    break
                except Exception:
                    if attempt == 3:
                        print(f"  [!] {stype} offset {off} 중단", file=sys.stderr)
                        d = None
                        break
                    time.sleep(3 * (attempt + 1))
            if d is None:
                break
            acts = d.get("activities", [])
            for a in acts:
                rows.append({"mol": a.get("molecule_chembl_id"),
                             "smiles": a.get("canonical_smiles"),
                             "val": a.get("standard_value"),
                             "unit": a.get("standard_units"),
                             "rel": a.get("standard_relation"),
                             "type": stype,
                             "doc": a.get("document_chembl_id")})
            total = d["page_meta"]["total_count"]
            off += page
            if off >= total or not acts or off >= cap:
                break
    return rows


def best_measurements(rows: list[dict]):
    """분자별 최량 측정. '=' 와 '<' 는 세기의 하한, '>' 는 약함의 증거로 따로 둔다."""
    best: dict[str, tuple[float, str, str]] = {}
    greater: dict[str, list[tuple[float, str, str]]] = collections.defaultdict(list)
    smiles: dict[str, str] = {}
    for r in rows:
        mol, smi, val, unit, rel = r["mol"], r["smiles"], r["val"], r["unit"], r["rel"]
        if not mol or not smi or unit != "nM" or val is None:
            continue
        try:
            v = float(val)
        except (TypeError, ValueError):
            continue
        smiles[mol] = smi
        rec = (v, r["type"], r.get("doc") or "")
        if rel in ("=", "<"):
            if mol not in best or v < best[mol][0]:
                best[mol] = rec
        elif rel == ">":
            greater[mol].append(rec)
    return best, greater, smiles


def auc(labels, score) -> float:
    pairs = sorted(zip(score, labels), key=lambda t: -t[0])
    pos = sum(labels)
    neg = len(labels) - pos
    if not pos or not neg:
        return float("nan")
    tp = fp = 0
    prev_fpr = area = 0.0
    for _, y in pairs:
        if y:
            tp += 1
        else:
            fp += 1
            fpr = fp / neg
            area += (fpr - prev_fpr) * (tp / pos)
            prev_fpr = fpr
    return area


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gene", required=True)
    ap.add_argument("--target", required=True, help="ChEMBL 타깃 ID")
    ap.add_argument("--activities", default=None, help="받아 둔 활성 jsonl (없으면 ChEMBL 조회)")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--potent-max", type=float, default=100.0, help="활성 상한 nM")
    ap.add_argument("--weak-min", type=float, default=1000.0, help="decoy 하한 nM")
    ap.add_argument("--k", type=int, default=6, help="활성 1종당 decoy 수")
    ap.add_argument("--mw-tol", type=float, default=25.0)
    ap.add_argument("--rotb-tol", type=int, default=1)
    ap.add_argument("--div", type=float, default=0.45, help="활성 다양성 상한 (ECFP4 Tanimoto)")
    ap.add_argument("--cap", type=int, default=200, help="활성 수 상한")
    ap.add_argument("--mw-min", type=float, default=200.0)
    ap.add_argument("--mw-max", type=float, default=600.0)
    ap.add_argument("--max-amide", type=int, default=6, help="펩타이드 걸러내기")
    ap.add_argument("--force-active", default="",
                    help="다양성 필터와 무관하게 반드시 활성으로 넣을 ChEMBL ID "
                         "(쉼표 구분). 벤치마크 회수 검사용 승인약을 넣는다 — "
                         "2026-12-25 EGLN1 평가셋에서 록사두스타트 등 4종이 "
                         "다양성 필터에 걸려 전부 빠졌고, 그 탓에 파이프라인의 "
                         "벤치마크 회수 검사가 0/4 로 비었다.")
    ap.add_argument("--seed", type=int, default=1023)
    args = ap.parse_args()

    from rdkit import Chem, DataStructs, RDLogger
    from rdkit.Chem import Descriptors, rdFingerprintGenerator, rdMolDescriptors
    from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
    RDLogger.DisableLog("rdApp.*")

    random.seed(args.seed)
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=4096)
    pains_params = FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
    pains = FilterCatalog(pains_params)

    if args.activities:
        rows = [json.loads(l) for l in Path(args.activities).read_text().splitlines() if l.strip()]
    else:
        rows = fetch_activities(args.target)
    print(f"[1] 활성 레코드 {len(rows)}행")

    best, greater, smiles = best_measurements(rows)

    def described(mol_id: str, value: float, atype: str, doc: str):
        mol = Chem.MolFromSmiles(smiles[mol_id])
        if mol is None:
            return None
        mw = Descriptors.MolWt(mol)
        if not (args.mw_min <= mw <= args.mw_max):
            return None
        if rdMolDescriptors.CalcNumAmideBonds(mol) >= args.max_amide:
            return None
        return {"chembl_id": mol_id, "smiles": smiles[mol_id], "mol": mol,
                "mw": round(mw, 2),
                "rotb": rdMolDescriptors.CalcNumRotatableBonds(mol),
                "pains": pains.HasMatch(mol),
                "affinity_nm": value, "affinity_type": atype, "doc": doc,
                "fp": gen.GetFingerprint(mol)}

    actives, pool = [], []
    for mol_id, (v, atype, doc) in best.items():
        d = described(mol_id, v, atype, doc)
        if d is None:
            continue
        if v <= args.potent_max:
            actives.append(d)
        elif v >= args.weak_min:
            pool.append(d)
    for mol_id, recs in greater.items():
        if mol_id in best or mol_id not in smiles:
            continue
        v, atype, doc = max(recs, key=lambda r: r[0])
        if v < args.weak_min:
            continue
        d = described(mol_id, v, atype, doc)
        if d is not None:
            pool.append(d)
    print(f"[2] 활성 후보 {len(actives)}종 · 실측 약한 화합물 {len(pool)}종")

    # 활성 다양성 필터 — 센 것부터 보며 서로 div 미만인 것만 남긴다.
    # 강제 포함(--force-active)은 필터 전에 먼저 넣는다. 벤치마크 회수 검사는
    # 승인약이 라이브러리에 있어야 성립하는데, 승인약은 대개 medchem 시리즈의
    # 한가운데라 다양성 필터에 가장 먼저 걸린다.
    forced_ids = [i.strip().upper() for i in args.force_active.split(",") if i.strip()]
    actives.sort(key=lambda d: d["affinity_nm"])
    by_id = {d["chembl_id"].upper(): d for d in actives}
    keep, forced_in, forced_missing = [], [], []
    for fid in forced_ids:
        if fid in by_id:
            keep.append(by_id[fid])
            forced_in.append(fid)
        else:
            forced_missing.append(fid)
    for a in actives:
        if a["chembl_id"].upper() in forced_in:
            continue
        if all(DataStructs.TanimotoSimilarity(a["fp"], b["fp"]) < args.div for b in keep):
            keep.append(a)
        if len(keep) >= args.cap:
            break
    print(f"[3] 다양성 필터 후 활성 {len(keep)}종 (상한 {args.div})")
    if forced_ids:
        print(f"    강제 포함 {len(forced_in)}/{len(forced_ids)}종"
              + (f" · 활성 조건 미달이라 못 넣음: {', '.join(forced_missing)}"
                 if forced_missing else ""))

    # 분자량 짝짓기 — 큰 쪽과 작은 쪽을 반씩. 한쪽으로만 뽑으면 분자량이 라벨을 가른다.
    used: set[str] = set()
    chosen: list[tuple[dict, list[dict]]] = []
    half = args.k // 2
    unmatched = 0
    for a in keep:
        cand = [j for j, d in enumerate(pool)
                if d["chembl_id"] not in used
                and abs(d["mw"] - a["mw"]) <= args.mw_tol
                and abs(d["rotb"] - a["rotb"]) <= args.rotb_tol]
        hi = [j for j in cand if pool[j]["mw"] >= a["mw"]]
        lo = [j for j in cand if pool[j]["mw"] < a["mw"]]
        if len(hi) < half or len(lo) < args.k - half:
            unmatched += 1
            continue
        random.shuffle(hi)
        random.shuffle(lo)
        pick = hi[:half] + lo[:args.k - half]
        for j in pick:
            used.add(pool[j]["chembl_id"])
        chosen.append((a, [pool[j] for j in pick]))
    A = [c[0] for c in chosen]
    D = [d for c in chosen for d in c[1]]
    print(f"[4] 짝짓기 완료 — 활성 {len(A)} · decoy {len(D)} (짝 못 채운 활성 {unmatched})")
    if not A:
        print("[!] 활성이 하나도 짝지어지지 않았다. --k 를 줄이거나 --mw-tol 을 넓힐 것.",
              file=sys.stderr)
        return 1

    labels = [1] * len(A) + [0] * len(D)
    rows_all = A + D
    prop_auc = {"mw": round(auc(labels, [r["mw"] for r in rows_all]), 4),
                "rotb": round(auc(labels, [r["rotb"] for r in rows_all]), 4)}
    print(f"[5] 물성 단독 AUC {prop_auc}")

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    eval_path = out_dir / "library_eval_chembl.jsonl"
    with eval_path.open("w") as fh:
        for r, y in zip(rows_all, labels):
            fh.write(json.dumps({
                "smiles": r["smiles"], "chembl_id": r["chembl_id"], "pref_name": "",
                "label": "known_active" if y else "decoy",
                "source": f"chembl_{args.target}_" + ("potent" if y else "weak"),
                "measured_inactive": not y, "protected": False,
                "rotb": r["rotb"], "mw": r["mw"], "pains": bool(r["pains"]),
                "affinity_nm": r["affinity_nm"], "affinity_type": r["affinity_type"],
                "doc": r["doc"],
            }, ensure_ascii=False) + "\n")
    sha = hashlib.sha256(eval_path.read_bytes()).hexdigest()

    stats = {
        "gene": args.gene, "target_chembl_id": args.target, "seed": args.seed,
        "source": f"ChEMBL {args.target} — 활성과 decoy 를 같은 타깃에서 뽑았다",
        "activity_types": list(TYPES),
        "n_activity_rows": len(rows),
        "n_active_candidates": len(actives), "n_weak_pool": len(pool),
        "n_active_after_diversity": len(keep), "n_active_unmatched": unmatched,
        "thresholds_nm": {"potent_max": args.potent_max, "weak_min": args.weak_min},
        "matching": {"k": args.k, "mw_tol": args.mw_tol, "rotb_tol": args.rotb_tol,
                     "diversity_cap": args.div, "leak_cap": None},
        "forced_actives": {"requested": forced_ids, "included": forced_in,
                           "missing": forced_missing},
        "property_only_auc": prop_auc,
        "eval": {"n_total": len(rows_all), "n_active": len(A),
                 "active_fraction": round(len(A) / len(rows_all), 5),
                 "sha256": sha, "file": eval_path.name},
    }
    (out_dir / "library_stats_chembl.json").write_text(
        json.dumps(stats, ensure_ascii=False, indent=2) + "\n")
    print(f"[6] {eval_path} · sha256 {sha[:16]}…")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
