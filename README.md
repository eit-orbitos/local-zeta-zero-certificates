# Local certificates for simple zeta zeros and the gaps between them

Toni Mladenovski and Mihail Mladenski. Manuscript and reproducibility materials.

Open **Paper_A_Local_Zeta.pdf**. The source is in **Paper_A_Local_Zeta.tex**. The first full zeta gap required 294 midpoint, 70 chord and 12 cubic Hermite scalar evaluations. The Lehmer case required 6, 3 and 4. A separate 1,000-gap interior benchmark and an odd quadratic Dirichlet example of conductor 400031 are included.

- See `code/README.md` for dependencies and reproduction commands.
- `records/certificates.json`, `controls.json`, `metrics.csv` and `root_replay/` preserve both original zeta witnesses and adverse controls.
- `records/hermite_times.csv` records rotated-order timings. The two width-factor CSVs use smaller targets. `kernel_recheck.json` gives the rational curvature enclosure.
- `records/quadratic_gap.json` records the two Dirichlet brackets and eight rational cells. `quadratic_crosscheck.json` uses a separate evaluation of L-values.
- The two `first_1000_gaps` CSVs record all outcomes. `sweep_summary.csv` gives paired aggregate counts. Figure 3 uses a fixed cohort for its cost plot.
- Run `sha256sum -c SHA256SUMS.txt` before regenerating files. Repeated timings, plot metadata and rebuilt PDFs can vary by environment.

## Citation and reuse

CITATION.cff gives the preferred citation. LICENSES.md specifies the terms for the manuscript, records and software.
