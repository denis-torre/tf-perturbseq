# Per-series review files

One file per series key (`archs4-<key>.json`), the source of truth for which samples exist in a series, how they are grouped and which comparisons are run. Edit in place; git is the history.

- `samples`: regenerable. The 04 filtered metadata with the 05 classifier columns overlaid. Rewritten by `refreshSeriesSamples` after a filter or classifier rerun; never edited by hand.
- `status` (approved | ignored | unreviewed), `note`, `triage`, `groups`, `comparisons`: curated.
- Only `groups` (GSM set and labels) and each comparison's `perturbation`/`controls` affect computed outputs. Changing anything else never invalidates counts or DESeq2.
- `triage` holds the 2026-10-04 agent review verdicts (MISSED_LOF | POSSIBLE | NO) for series the classifier skipped.

`archive/` holds the unified review JSONs this layout replaced (`..._20261004_185109.json` is the last, split into these files). Their curation came from the Grouping bench artifact as of 2026-09-21, overridden for 35 series with fixes from Audit Bench, plus script-added entries from rounds 1-6.
