# Completed short D-box–Cdc20 MD series

The production series finished on 28 November 2026: two parental starts × four sequence combinations × two velocity seeds × 2 ns = 16 trajectories, 32 ns. All runs are reported. No FoldX results were generated. The ZBR, V590M, Anapc10 and complete APC/C are outside the capped Emi2 535–560 / Cdc20 117–454 systems.

The frozen config and plan are under `work/`; selected original MD data are a versioned public asset listed in `../revision_analysis/data_assets.json`. Fetch them with `python revision_analysis/fetch_data.py --group md` from the repository root. Read the source-recorded execution evidence in `work/reports/execution_evidence.json`. The analysis interval is 0.4–2.0 ns, 161 frames per run. RMSD is relative to the prepared start after Cdc20 fitting; initial-contact sets differ between starts and are compared within each start.

The force-field XML is `amber14/tip3pfb.xml` (TIP3P-FB). The executed config retains its legacy `water_model: tip3p` metadata string so the historical hash is preserved; XML files determined the simulation water parameters. Do not change the frozen config midway through analysis.

For CPU endpoint checks and the original summaries, install OpenMM 8.6.1 and the numerical analysis dependencies, then run from the repository root:

```bash
python revision_experiment/analyze_md_results.py --work revision_data/md/work
```

This reads completed trajectories/metrics and final states; it does not launch production MD. `PROTOCOL.md` and `VALIDATION.md` retain preparation and execution details. The workflow now accepts `--audit-data` or the public default audited JSON input rather than requiring a private corpus. The distribution-change manifest distinguishes executed hashes from portability edits. Original force-field and prepared-state data are preserved.

The optional FoldX branch and new production commands are not part of this reproduction entry point. Short local stability and contact retention are descriptive; they do not determine affinity, inhibition, equivalence or slow functional effects.
