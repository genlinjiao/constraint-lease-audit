#!/usr/bin/env python3
"""Wodke 2013 -> Gaspari 2020 same-lineage matched-pair analysis (canonical implementation).

Deterministic globally-greedy token-Jaccard matching at threshold 0.7, with
threshold sensitivity sweep 0.60-0.80. Produces every number quoted in
manuscript Results R3. Added in the Briefings revision round so that the
matched-pair analysis is fully re-derivable from the deposited artefacts
(the previously reported implementation was not included in the package).
"""
import csv
import math
import re
from pathlib import Path

HERE = Path(__file__).parent
J = HERE / "judgements"


def load(p):
    rows = list(csv.DictReader(open(p, encoding="utf-8")))
    for r in rows:
        for k in list(r.keys()):
            if k.startswith("\ufeff"):
                r[k[1:]] = r.pop(k)
    return rows


def toks(name):
    return set(t for t in re.split(r"[^A-Za-z0-9]+", (name or "").lower()) if len(t) >= 2)


def match(w, g, thr):
    pairs = []
    for wi, wr in enumerate(w):
        tw = toks(wr["Name"])
        for gi, gr in enumerate(g):
            tg = toks(gr["Name"])
            if not tw or not tg:
                continue
            j = len(tw & tg) / len(tw | tg)
            if j >= thr:
                pairs.append((j, wi, gi))
    pairs.sort(key=lambda x: (-x[0], x[1], x[2]))  # deterministic tie-break
    uw, ug = set(), set()
    for j, wi, gi in pairs:
        if wi in uw or gi in ug:
            continue
        uw.add(wi)
        ug.add(gi)
    return uw, ug


def mcnemar_exact(b, c):
    """two-sided exact binomial McNemar p."""
    n = b + c
    k = min(b, c)
    p = sum(math.comb(n, i) for i in range(0, k + 1)) / 2 ** n * 2
    return min(1.0, p)


def binom_upper_ci(k, n, z=1.96):
    """Wilson upper bound for k/n at ~95%."""
    if n == 0:
        return float("nan")
    phat = k / n
    den = 1 + z * z / n
    centre = phat + z * z / (2 * n)
    adj = z * math.sqrt(phat * (1 - phat) / n + z * z / (4 * n * n))
    return (centre + adj) / den


def main():
    w = load(J / "wodke2013_reaction_judgements.csv")
    g = load(J / "gaspari2020_reaction_judgements.csv")
    out = {}
    for thr in (0.60, 0.65, 0.70, 0.75, 0.80):
        uw, ug = match(w, g, thr)
        wmap = {i: r for i, r in enumerate(w)}
        gmap = {i: r for i, r in enumerate(g)}
        m = len(uw)
        wid = sum(1 for i in uw if wmap[i]["uniqueness"] == "identified")
        gid = sum(1 for i in ug if gmap[i]["uniqueness"] == "identified")
        a = b = c = 0  # a=both id, b=wodke id only (regression), c=gaspari id only (gain)
        for wi in sorted(uw):
            gi = min(ug)  # placeholder; need pair mapping
        # pair mapping: re-run assignment recording pairs
        pairs = []
        for wi, wr in enumerate(w):
            tw = toks(wr["Name"])
            for gi, gr in enumerate(g):
                tg = toks(gr["Name"])
                if not tw or not tg:
                    continue
                j = len(tw & tg) / len(tw | tg)
                if j >= thr:
                    pairs.append((j, wi, gi))
        pairs.sort(key=lambda x: (-x[0], x[1], x[2]))
        uw2, ug2 = set(), set()
        pair_list = []
        for j, wi, gi in pairs:
            if wi in uw2 or gi in ug2:
                continue
            uw2.add(wi)
            ug2.add(gi)
            pair_list.append((wi, gi))
        a = b = c = 0
        for wi, gi in pair_list:
            wi_id = wmap[wi]["uniqueness"] == "identified"
            gi_id = gmap[gi]["uniqueness"] == "identified"
            if wi_id and gi_id:
                a += 1
            elif wi_id and not gi_id:
                b += 1
            elif gi_id and not wi_id:
                c += 1
        # gains: gaspari identified among previously non-identified wodke side
        unmatched_g = [gmap[i] for i in range(len(g)) if i not in ug2]
        uid_un = sum(1 for r in unmatched_g if r["uniqueness"] == "identified")
        row = {
            "threshold": thr,
            "matched": m,
            "wodke_identified_in_matched": wid,
            "gaspari_identified_in_matched": gid,
            "wodke_rate": round(wid / m, 4) if m else None,
            "gaspari_rate": round(gid / m, 4) if m else None,
            "delta_pp": round((gid - wid) / m * 100, 2) if m else None,
            "both_identified": a,
            "regressions_wodke_only": b,
            "gains_gaspari_only": c,
            "mcnemar_exact_p": round(mcnemar_exact(b, c), 5) if (b + c) else 1.0,
            "regression_upper_ci_95": round(binom_upper_ci(b, m), 4) if m else None,
            "unmatched_gaspari": len(unmatched_g),
            "unmatched_identified": uid_un,
            "unmatched_identified_rate": round(uid_un / len(unmatched_g), 4) if unmatched_g else None,
        }
        out[thr] = row
        print(json.dumps(row, ensure_ascii=False))
    json.dump(out, open(HERE / "match_analysis_results.json", "w"), indent=2, ensure_ascii=False)
    print("written: match_analysis_results.json")


if __name__ == "__main__":
    import json
    main()
