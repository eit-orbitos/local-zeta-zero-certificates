# Computational reproduction

Run standard Python with assertions enabled on x86-64 Linux (LP64). The recorded environment used Python 3.12.16, python-flint 0.9.0, GNU MPFI 1.5.4, MPFR 4.2.2, SymPy 1.14.0 and mpmath 1.3.0. Matplotlib generates the figures. Install the two native shared libraries via your system, and the Python requirements with pip. In this package's root directory run

    python -m pip install -r requirements.txt
    python code/replay_roots.py --output local_root_replay
    python code/certify.py --output local_cells
    diff -u records/certificates.json local_cells/certificates.json
    diff -u records/metrics.csv local_cells/metrics.csv
    diff -u records/controls.json local_cells/controls.json
    python code/figures.py
    pdflatex -interaction=nonstopmode -halt-on-error Paper_A_Local_Zeta.tex
    pdflatex -interaction=nonstopmode -halt-on-error Paper_A_Local_Zeta.tex

The root wrapper runs the unmodified precursor drivers in a temporary work tree, checks mathematical records against the supplied hashes, then copies results to a new directory. Platform timings vary. The high-height indexed check shares FLINT with the main high-height evaluator. The original drivers needed by the root wrapper are bundled. Timing results do not determine the validity of the interval certificates. The two fresh stages and the polynomial and tamper controls are described in the manuscript. Section 4 of the manuscript gives the analytic error bounds for both numerical backends.

## Cubic interpolation, Dirichlet example and gap survey

From the package root, create a writable output directory and run

    mkdir -p local_extra
    python code/compare_hermite.py local_extra/hermite_times.csv
    python code/compare_hermite.py local_extra/half.csv --factor 1/2 --repeats 1
    python code/compare_hermite.py local_extra/quarter.csv --factor 1/4 --repeats 1
    python code/quadratic_gap.py local_extra/quadratic_gap.json
    python code/check_quadratic_gap.py local_extra/quadratic_gap.json > local_extra/quadratic_crosscheck.json
    cmp records/quadratic_gap.json local_extra/quadratic_gap.json
    python code/gap_sweep.py local_extra/first_1000_gaps.csv
    python code/gap_sweep.py local_extra/first_1000_gaps_wide.csv --wide
    cmp records/first_1000_gaps.csv local_extra/first_1000_gaps.csv
    cmp records/first_1000_gaps_wide.csv local_extra/first_1000_gaps_wide.csv
    python code/summarize_sweep.py

The summary script reads the two files under records/, validates their design, writes the summary there and generates Figure 3. Rebuild the PDF after generating the figures. Slopes and values are separately counted even when two methods request the same input. The survey does not measure machine time, and the two Dirichlet value implementations share Arb.
