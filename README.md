# Constraint Lease Audit Protocol

**A freeze-first, mechanically-mapped audit protocol for parameter provenance and document-grounded identifiability in published computational models of biology.**

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

Companion repository for the manuscript submitted to *Computational Biology and Chemistry* (2026).

## What is this?

Published computational biology models are heavily reused, but the provenance of
their parameters is rarely examined systematically: which values carry a document
anchor, which are model-constructed or assumption-dependent, and which are
unanchored? This repository contains the audit artefacts and reproducibility
pipeline described in the manuscript.

The protocol is a **Level 1 document-traceability audit** (not formal mathematical
identifiability and not independent experimental validation). Its shares are
protocol-conditional, depend on frozen format-specific keys, and are descriptive
rather than repository-level estimates.

## Repository contents

- `judgements/` — per-item judgement tables for the four item-level models
  (Karr et al. 2012, 154 parameters; O'Hara–Rudy 2011 CiPA variant C, 262
  parameters; Wodke et al. 2013, 306 reactions; Gaspari et al. 2020, 489
  reactions).
- `freeze/` — six model-audit freeze records and the strict-variant policy record.
- `reliability/` — frozen second-coding protocol, stratified sample, blind input,
  coder output, initial agreement report, author tags, reconciled disagreement
  analysis, and Related Supplementary Tables S2–S4. Note: `agreement_report.json`
  is the initial deposited summary; the reconciled record-level analysis is in
  `reliability_disagreement_analysis.json` and Supplementary Table S3.
- `tables/` — Supplementary Tables S1–S4.
- `gap_morphology_library.json` — provisional eight-form gap-morphology taxonomy.
- `six_model_comparison.json`, `e1_gated_verdict.json`,
  `lease_consumption_report.json` — comparison, version-governance verdict, and
  consumer-side demo outputs.
- `match_analysis.py`, `match_analysis_results.json`, `match_spotcheck.json` —
  matched-pair generation analysis.
- `schema/`, `demo/` — schema and consumer-side demonstration code.
- `figures/` — manuscript figure files (PNG and PDF).

## Quick start

```bash
python3 demo/lease_consumption_demo.py
python3 schema/constraint_census_schema_v15.py
```

## Key findings (see manuscript)

- Across four item-level models, document-anchored shares (schema state
  `identified`) are Karr 58.4%, ORd 49.6%, Wodke 51.0%, and Gaspari 62.8%;
  these are protocol-conditional and not comparable as model-quality scores.
- A strict key variant lowers the Karr share from 58.4% to 17.5%.
- An exploratory LLM-assisted second-coding pilot gives 60.3% raw agreement
  (κ = 0.395, n = 151 valid pairs) — below the pre-registered threshold; this is
  not human inter-rater reliability.
- The eight-form gap taxonomy is provisional and unvalidated on an independent
  model family.
- The repository entries examined did not provide distinct, usable historical
  model files sufficient for systematic longitudinal provenance auditing.

## License

MIT — see [LICENSE](LICENSE).