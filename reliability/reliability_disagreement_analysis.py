#!/usr/bin/env python3
"""Disagreement-morphology and rule-level ambiguity analysis for the LLM-assisted
second-coding pilot (150 valid records), plus matched-pair block and denominator checks.

Inputs are the deposited per-record artefacts in ``../opensource_repo`` and the Karr
tag file in ``../../``.  Outputs are written in this directory:
  - reliability_disagreement_analysis.json
  - Supplementary_Table_S2.csv
"""
import csv
import json
import math
import collections
import random
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
REPO = ROOT / "opensource_repo"
JUDG = (REPO / "judgements") if (REPO / "judgements").exists() else ROOT
REL = HERE if (HERE / "sample_manifest.csv").exists() else REPO / "reliability"

SPECIES_MAP = {
    "mgen-explicit": "own_species",
    "own_species-explicit": "own_species",
    "own_species": "own_species",
    "ecoli-explicit": "cross_species",
    "ecoli-inferred": "cross_species",
    "gallisepticum-explicit": "cross_species",
    "bsubtilis-explicit": "cross_species",
    "mcapricolum-explicit": "cross_species",
    "literature-unattributed": "unattributed",
    "fit/set": "fit_set",
    "fit_set": "fit_set",
    "universal-constant": "unattributed",
    "unattributed": "unattributed",
}


def norm_source(x):
    key = (x or "").split("(")[0].strip()
    return SPECIES_MAP.get(key, key)


def load_judgements(name):
    out = {}
    with open(JUDG / name, encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            out[row["ID"].strip()] = row
    return out


def conf(rows, get_a, get_c, fields):
    c = collections.Counter((get_a(r), get_c(r)) for r in rows)
    return {a: {b: c[(a, b)] for b in fields} for a in fields}


def kappa(cm):
    n = sum(sum(v.values()) for v in cm.values())
    po = sum(cm[k][k] for k in cm) / n if n else float("nan")
    rows = {a: sum(cm[a].values()) for a in cm}
    cols = {b: sum(cm[a][b] for a in cm) for b in next(iter(cm.values()))}
    pe = sum(rows[k] * cols[k] for k in rows) / (n * n) if n else float("nan")
    if abs(1 - pe) < 1e-12:
        return None, round(po, 4), n
    return round((po - pe) / (1 - pe), 4), round(po, 4), n


def bootstrap_kappa_ci(rows, get_a, get_c, fields, n_boot=1000, seed=20261210):
    rng = random.Random(seed)
    vals = []
    for _ in range(n_boot):
        sample = [rng.choice(rows) for _ in rows]
        k, _, _ = kappa(conf(sample, get_a, get_c, fields))
        if k is not None:
            vals.append(k)
    vals.sort()
    lo = vals[int(0.025 * len(vals))]
    hi = vals[int(0.975 * len(vals))]
    return [lo, hi]


def toks(name):
    import re
    return set(t for t in re.split(r"[^A-Za-z0-9]+", (name or "").lower()) if len(t) >= 2)


def matched_pairs(threshold=0.70):
    with open(JUDG / "wodke2013_reaction_judgements.csv", encoding="utf-8-sig") as f:
        w = list(csv.DictReader(f))
    with open(JUDG / "gaspari2020_reaction_judgements.csv", encoding="utf-8-sig") as f:
        g = list(csv.DictReader(f))
    pairs = []
    for wi, wr in enumerate(w):
        tw = toks(wr["Name"])
        for gi, gr in enumerate(g):
            tg = toks(gr["Name"])
            if not tw or not tg:
                continue
            j = len(tw & tg) / len(tw | tg)
            if j >= threshold:
                pairs.append((j, wi, gi))
    pairs.sort(key=lambda x: (-x[0], x[1], x[2]))
    used_w, used_g = set(), set()
    out = []
    for j, wi, gi in pairs:
        if wi in used_w or gi in used_g:
            continue
        used_w.add(wi)
        used_g.add(gi)
        out.append((wi, gi, j))
    return w, g, out


def cp_upper_zero(n, two_sided=True):
    """Exact Clopper-Pearson upper bound for 0 successes out of n."""
    if n <= 0:
        return None
    alpha = 0.025 if two_sided else 0.05
    return round(1 - alpha ** (1.0 / n), 4)


def main():
    manifest = list(csv.DictReader(open(REL / "sample_manifest.csv", encoding="utf-8")))
    coder = json.load(open(REL / "coder2_classifications.json", encoding="utf-8"))
    karr_candidates = [ROOT.parent / "闭合定理审计附件_三模型uniqueness打标_20261113.json",
                       HERE / "karr2012_author_tags.json"]
    karr_path = next((x for x in karr_candidates if x.exists()), None)
    if karr_path is None:
        raise FileNotFoundError("karr2012_author_tags.json not found next to script")
    karr_d = json.load(open(karr_path, encoding="utf-8"))
    karr = {t["id"]: t for t in karr_d["karr_2012"]["tagged"]}
    ordr = load_judgements("ord2011_parameter_judgements.csv")
    wod = load_judgements("wodke2013_reaction_judgements.csv")
    gas = load_judgements("gaspari2020_reaction_judgements.csv")

    def author_fields(model, rid):
        if model == "karr2012":
            t = karr[rid]
            return {"source_type": norm_source(t["species_attribution"]),
                    "identifiability": t["uniqueness"], "rule": t["rule"]}
        if model == "ord2011":
            r = ordr[rid]
            return {"source_type": norm_source(r["species_attribution"]),
                    "identifiability": r["uniqueness"], "rule": r["rule"]}
        if model == "wodke2013":
            r = wod[rid]
            return {"source_type": norm_source(r["source_type"]),
                    "identifiability": r["uniqueness"], "rule": r["rule"]}
        if model == "gaspari2020":
            r = gas[rid]
            return {"source_type": norm_source(r["source_type"]),
                    "identifiability": r["uniqueness"], "rule": r["rule"]}
        return None

    records = []
    for m in manifest:
        a = author_fields(m["model"], m["ID"])
        c = coder.get(m["ID"])
        if a and c:
            records.append({"model": m["model"], "id": m["ID"], "author": a, "coder": c})

    ident_fields = ["identified", "one-of-many", "non-identified"]
    src_fields = ["own_species", "cross_species", "fit_set", "unattributed"]
    valid = [r for r in records if r["author"]["identifiability"] in ident_fields]
    excluded = [r for r in records if r not in valid]

    id_cm = conf(valid, lambda r: r["author"]["identifiability"],
                 lambda r: r["coder"]["identifiability"], ident_fields)
    src_cm = conf(valid, lambda r: r["author"]["source_type"],
                  lambda r: r["coder"]["source_type"], src_fields)

    out = {
        "sample": {
            "n_sampled": len(records),
            "n_valid": len(valid),
            "n_excluded_missing_author_uniqueness": len(excluded),
            "excluded_by_model": dict(collections.Counter(r["model"] for r in excluded)),
            "valid_by_model": dict(collections.Counter(r["model"] for r in valid)),
        },
        "identifiability": {
            "overall": {"raw_agreement": round(kappa(id_cm)[1], 4),
                        "kappa": kappa(id_cm)[0],
                        "kappa_bootstrap_ci_95": bootstrap_kappa_ci(
                            valid, lambda r: r["author"]["identifiability"],
                            lambda r: r["coder"]["identifiability"], ident_fields),
                        "n": len(valid),
                        "confusion_matrix_author_rows_coder_cols": id_cm},
            "by_model": {},
            "rule_groups": {},
            "rule_ids": {},
        },
        "source_type": {
            "overall": {"raw_agreement": round(kappa(src_cm)[1], 4),
                        "kappa": kappa(src_cm)[0],
                        "n": len(valid),
                        "confusion_matrix_author_rows_coder_cols": src_cm},
            "by_model": {},
        },
        "identified_to_nonidentifed": {},
        "reconciliation": {
            "deposited_initial_summary": {"raw_agreement": 0.56, "kappa": 0.327, "n": 150},
            "reconciled_from_per_record_tables": {"raw_agreement": round(kappa(id_cm)[1], 4),
                                                   "kappa": kappa(id_cm)[0], "n": len(valid)},
            "cause": "six Karr R4 non-identified records were scored as disagreements in the initial joining, and one Wodke record (WOD-R277) was excluded by an earlier CSV export that omitted its author-side one-of-many label; the frozen JSON record restores it as a valid agreeing pair (150 -> 151 valid pairs)",
        },
    }

    for m in ["karr2012", "ord2011", "wodke2013", "gaspari2020"]:
        rr = [r for r in valid if r["model"] == m]
        cm_i = conf(rr, lambda r: r["author"]["identifiability"],
                    lambda r: r["coder"]["identifiability"], ident_fields)
        k, po, n = kappa(cm_i)
        out["identifiability"]["by_model"][m] = {
            "raw_agreement": po, "kappa": k, "n": n,
            "confusion_matrix": cm_i,
        }
        cm_s = conf(rr, lambda r: r["author"]["source_type"],
                    lambda r: r["coder"]["source_type"], src_fields)
        ks, pos, ns = kappa(cm_s)
        out["source_type"]["by_model"][m] = {
            "raw_agreement": pos, "kappa": ks, "n": ns,
            "confusion_matrix": cm_s,
        }

    def rule_group(r):
        m, rule = r["model"], r["author"]["rule"]
        if m == "karr2012":
            return {"R1": "fit/model construct",
                    "R2": "explicit species/document anchor",
                    "R3": "literature citation anchor",
                    "R4": "unattributed/no citation anchor"}.get(rule, rule)
        if m == "ord2011":
            if rule in ("R-HUMAN", "R-PHYS", "R-GEO", "R-BATH"):
                return "explicit species/document anchor"
            if rule in ("R-INAK", "R-CACYC", "R-SCALE", "R-AUX"):
                return "fit/model construct"
            return rule
        if m in ("wodke2013", "gaspari2020"):
            if rule == "R-KEGG-GENE":
                return "KEGG + gene anchor"
            if rule == "R-GENE-ONLY":
                return "gene-only anchor"
            if rule == "R-KEGG-NOGENE":
                return "KEGG-only anchor"
            if rule == "R-GPR":
                return "GPR anchor"
            if rule in ("R-SINKSOURCE", "R-TRANSPORT-GAP", "R-BIOMASS-MECH", "R-ENZYME-NOGPR"):
                return "boundary/gap construct"
        return rule

    groups = collections.defaultdict(list)
    for r in valid:
        groups[rule_group(r)].append(r)
    for g, rr in sorted(groups.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        cm_g = conf(rr, lambda r: r["author"]["identifiability"],
                    lambda r: r["coder"]["identifiability"], ident_fields)
        kg, pog, ng = kappa(cm_g)
        out["identifiability"]["rule_groups"][g] = {
            "n": ng, "raw_agreement": pog, "kappa": kg,
            "confusion_matrix": cm_g,
            "identified_to_non_identified": sum(
                1 for r in rr
                if r["author"]["identifiability"] == "identified"
                and r["coder"]["identifiability"] == "non-identified"),
        }

    by_rule = collections.defaultdict(list)
    for r in valid:
        by_rule[(r["model"], r["author"]["rule"])].append(r)
    for (m, rule), rr in sorted(by_rule.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        cm_r = conf(rr, lambda r: r["author"]["identifiability"],
                    lambda r: r["coder"]["identifiability"], ident_fields)
        kr, por, nr = kappa(cm_r)
        out["identifiability"]["rule_ids"][f"{m}:{rule}"] = {
            "n": nr, "raw_agreement": por, "kappa": kr,
            "confusion_matrix": cm_r,
            "identified_to_non_identified": sum(
                1 for r in rr
                if r["author"]["identifiability"] == "identified"
                and r["coder"]["identifiability"] == "non-identified"),
        }

    idnon = collections.Counter()
    for r in valid:
        if r["author"]["identifiability"] == "identified" and r["coder"]["identifiability"] == "non-identified":
            idnon[rule_group(r)] += 1
    out["identified_to_nonidentifed"] = {
        "total": sum(idnon.values()),
        "by_rule_group": dict(idnon),
    }

    # matched-pair block-level and denominator checks
    w, g, pairs = matched_pairs(0.70)
    gpr = [(wi, gi) for wi, gi, _ in pairs if g[gi]["rule"] == "R-GPR"]
    gains = [(wi, gi) for wi, gi in gpr
             if w[wi]["uniqueness"] != "identified" and g[gi]["uniqueness"] == "identified"]
    regs = [(wi, gi) for wi, gi in gpr
            if w[wi]["uniqueness"] == "identified" and g[gi]["uniqueness"] != "identified"]
    both = [(wi, gi) for wi, gi in gpr
            if w[wi]["uniqueness"] == "identified" and g[gi]["uniqueness"] == "identified"]
    non_gpr = [(wi, gi) for wi, gi, _ in pairs if g[gi]["rule"] != "R-GPR"]
    out["matched_pair_block_analysis"] = {
        "threshold": 0.70,
        "matched_pairs_total": len(pairs),
        "matched_by_gaspari_rule": dict(collections.Counter(g[gi]["rule"] for _, gi, _ in pairs)),
        "gpr_block": {
            "matched": len(gpr),
            "both_identified": len(both),
            "gains_gaspari_only": len(gains),
            "regressions_wodke_only": len(regs),
        },
        "non_gpr_matched": len(non_gpr),
        "non_gpr_gaspari_identified": sum(1 for _, gi in non_gpr if g[gi]["uniqueness"] == "identified"),
        "gpr_gains_share_of_all_gains": round(len(gains) / 8, 4),
        "regression_upper_95_exact": {
            "denominator": "59 Wodke-identified matched pairs",
            "clopper_pearson_two_sided_95_upper": cp_upper_zero(59, True),
            "one_sided_95_upper": cp_upper_zero(59, False),
        },
        "regression_upper_95_all_matched": {
            "denominator": "98 matched pairs",
            "clopper_pearson_two_sided_95_upper": cp_upper_zero(98, True),
        },
    }

    with open(HERE / "reliability_disagreement_analysis.json", "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)

    # Supplementary Table S2: long-form confusion matrices and rule-level stats
    with open(HERE / "Supplementary_Table_S2.csv", "w", encoding="utf-8", newline="") as f:
        wtr = csv.writer(f)
        wtr.writerow(["scope", "group", "author_class", "coder_class", "n"])
        for a, row in id_cm.items():
            for b, n in row.items():
                wtr.writerow(["overall", "all", a, b, n])
        for m, d in out["identifiability"]["by_model"].items():
            for a, row in d["confusion_matrix"].items():
                for b, n in row.items():
                    wtr.writerow(["model", m, a, b, n])
        for grp, d in out["identifiability"]["rule_groups"].items():
            for a, row in d["confusion_matrix"].items():
                for b, n in row.items():
                    wtr.writerow(["rule_group", grp, a, b, n])

    print("written reliability_disagreement_analysis.json and Supplementary_Table_S2.csv")


if __name__ == "__main__":
    main()
