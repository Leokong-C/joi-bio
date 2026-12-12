#!/usr/bin/env python3
"""bias.compare 회귀 — INCOMPARABLE 에서도 하류가 읽는 키가 있어야 한다.

DEC-31. `INCOMPARABLE` 은 고장이 아니라 **활성이 적은 타깃의 정상 판정값**이다.
그런데 조기 return 이 `structures`·`benchmark_comparison` 보다 앞에 있어서
그 판정이 나오면 main() 이 KeyError 로 죽었고, compare 단계가 통째로 날아갔다.
타깃을 넓히는 순간 걸리는 자리라 회귀로 박아둔다.

실행: python3 -m tests.test_bias_keys  (저장소 루트에서)
"""
from core.validation.bias import compare

HULL = {"n": 10, "n_actives": 1}


def _arm(auc, ef1, bedroc, bench, pdb):
    return {
        "metrics": {"auc": auc, "ef1": ef1, "bedroc": bedroc, "benchmarks": bench, **HULL},
        "structure": {
            "pdb_id": pdb, "resolution": 2.0, "similarity": 1.0,
            "selection": "test", "ligand": "LIG",
        },
    }


def test_incomparable_keeps_downstream_keys() -> None:
    r = compare(_arm(0.5, None, None, {}, "6TOT"), _arm(0.5, None, None, {}, "6TP4"))
    assert r["verdict"] == "INCOMPARABLE", r["verdict"]
    for k in ("structures", "benchmark_comparison", "early_recognition_ratios"):
        assert k in r, f"{k} 누락 — main() 이 KeyError 로 죽는다"
    assert r["structures"]["treatment"]["pdb_id"] == "6TOT"
    assert r["structures"]["control"]["pdb_id"] == "6TP4"


def test_normal_path_unchanged() -> None:
    """11-18 오렉신1 실측값(실행 44279334031)으로 BIAS_LOW 재현."""
    r = compare(
        _arm(0.617, 2.857, 0.137, {"suvorexant": 10.0}, "6TOT"),
        _arm(0.640, 2.142, 0.153, {"suvorexant": 12.0}, "6TP4"),
    )
    assert r["verdict"] == "BIAS_LOW", r
    assert r["ef1_ratio"] == 1.334, r["ef1_ratio"]
    assert len(r["benchmark_comparison"]) == 1


if __name__ == "__main__":
    test_incomparable_keeps_downstream_keys()
    test_normal_path_unchanged()
    print("OK — bias.compare 회귀 2건 통과")
