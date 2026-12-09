#!/usr/bin/env python3
"""Replay a restricted two-trait slice of published Dalechampia models.

Inputs: rounded coefficients transcribed from Albertsen et al. 2021,
Evolution, doi:10.1111/evo.14136, Tables 1/2 and Eq. 4.
This does not fit a model to original individuals or test equivalence.
"""
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "data/evidence/dalechampia_2021_table_model_slice_source_20261209.json"
RECEIPT = ROOT / "data/evidence/dalechampia_2021_isopollen_model_replay_20261209.json"

def pars(r, u):
    v = 58 / 59 if r[4] is None else 1 / (1 + math.exp(-r[4]-r[5]*u))
    return v * math.exp(r[6]+r[7]*u), r[8]+r[9]*u, math.exp(r[10]+r[11]*u), r[12]+r[13]*u

def pollen(r, u, g):
    a, k, b, ell = pars(r, u)
    return a*math.exp(k*g), b*math.exp(ell*g)

def roots(r, u, limit=0.1):
    a, k, b, ell = pars(r, u)
    target = sum(pollen(r, 0, 0))
    def fn(g):
        return a*math.exp(k*g)+b*math.exp(ell*g)-target
    # A positive sum of exponentials is convex. Partition at its possible minimum.
    points = [-limit, limit]
    if k*ell < 0:
        critical = math.log(-b*ell/(a*k))/(k-ell)
        if -limit < critical < limit:
            points.insert(1, critical)
    candidates = [p for p in points if abs(fn(p)) < 1e-12]
    for lo, hi in zip(points, points[1:]):
        if fn(lo)*fn(hi) < 0:
            for _ in range(80):
                mid = (lo+hi)/2
                if fn(lo)*fn(mid) <= 0:
                    hi = mid
                else:
                    lo = mid
            candidates.append((lo+hi)/2)
    unique = []
    for x in sorted(candidates):
        if not unique or abs(x-unique[-1]) > 1e-8:
            unique.append(x)
    return unique

def main():
    source = json.loads(SOURCE.read_text())
    receipt = json.loads(RECEIPT.read_text())
    assert source["individual_data_retrieved"] is False
    assert len(source["rows"]) == len(receipt["data"]) == 8
    assert len({r[0] for r in source["rows"]}) == 8
    alpha, max_seeds = source["alpha"], source["max_seeds"]
    def seed(p):
        return max_seeds*alpha*p/(1+alpha*p)
    gains, output = [], []
    for r, old in zip(source["rows"], receipt["data"]):
        assert old["cohort"] == r[0]
        gain = seed(r[3]+10)-seed(r[3])
        gains.append(gain)
        assert abs(gain-old["mean_input_extra_10_seed"]) < 1e-10
        g = roots(r, 0.1)
        reference = [x["GSD"] for x in old["isopollen_roots"]]
        assert len(g) == len(reference)
        assert all(abs(x-y) < 1e-10 for x,y in zip(g,reference))
        assert all(abs(sum(pollen(r,.1,x))-sum(pollen(r,0,0))) < 1e-10 for x in g)
        sensitivity = [len(roots(r, u)) for u in (.05, .1, .15)]
        assert sensitivity == [v["n_roots"] for v in old["sensitivity"]]
        output.append({"cohort": r[0], "roots": g, "sensitivity": sensitivity})
    assert sum(r[1] for r in source["rows"]) == 1110
    assert sum(r[2] for r in source["rows"]) == 223
    assert sum(bool(x["roots"]) for x in output) == 3
    assert abs(max(gains)/min(gains)-receipt["summary"]["conditional_saturation_gain_ratio"]) < 1e-10
    print(json.dumps({"status":"PUBLISHED_POINT_ESTIMATE_REPLAY_ONLY","all_8_match":True,
                      "gain_ratio":max(gains)/min(gains),"solutions":output}, indent=2))

if __name__ == "__main__":
    main()
