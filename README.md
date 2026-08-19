# A constraint-based model predicts a cofactor-limited ceiling on the photobiomodulation response

Analysis code and computed results for the manuscript of the same name.

Charles C. and Raymond J., BioNutra Company Limited, Arusha, Tanzania, and
The Nelson Mandela African Institution of Science and Technology (NM-AIST), Arusha, Tanzania.
Correspondence: jofrey.raymond@nm-aist.ac.tz

## What this archive contains

All files sit at the repository root: six Python scripts (four compute, two render
figures), every result file they emit, and the four manuscript figures at 300 DPI.

Every number in the manuscript comes from these files. Nothing is hand-entered.

| Script | Produces | Manuscript |
| --- | --- | --- |
| `sunlight1_cofactor_ceiling.py` | `sunlight1_relief_sweep.csv`, `sunlight1_reassignment.csv`, `sunlight1_double_dissociation.csv`, `sunlight1_cofactor_ceiling.json` | Figures 1–2, Table 1 |
| `sunlight1_titration.py` | `sunlight1_titration.csv`, `sunlight1_titration.json` | Figure 3 |
| `sunlight1_population.py` | `sunlight1_population.csv`, `sunlight1_population.json` | Figure 4 |
| `sunlight1_rigor.py` | `sunlight1_rigor.json` | robustness battery |
| `fig_sunlight1_journal.py` | `fig_sunlight1_fig1/2.png/.tif` | Figures 1–2 |
| `fig_sunlight1_journal2.py` | `fig_sunlight1_fig3/4.png/.tif` | Figures 3–4 |

## The model is not redistributed here

The analysis runs on **Human-GEM v2.0.0 (Human2)**, an openly available community
reconstruction. It is not included in this archive; download `Human-GEM.xml` from

    https://github.com/SysBioChalmers/Human-GEM   (main branch)

and place it in the repository root beside the scripts. The file used for every
result reported here has

    SHA-256  cc5a4383c6116b0c91f4db089cc640f29aec7e840249b573b74d3792c9ca4a7a

Verify with `shasum -a 256 Human-GEM.xml` before running, so that any discrepancy in
the results is attributable to the model version rather than to the analysis.

## Environment

    Python   3.9
    cobra    0.31.1
    solver   GLPK (via optlang, the COBRApy default)
    numpy, matplotlib   for the figure scripts only

    pip install "cobra==0.31.1" matplotlib

Flux-variability analysis is called with `processes=1` under a `__main__` guard;
this is required on macOS, where the default multiprocessing start method will
otherwise re-import and re-load the model in each worker.

## Reproducing

Download `Human-GEM.xml` into the repository root, then:

    python3 sunlight1_cofactor_ceiling.py     # ~6 min
    python3 sunlight1_titration.py            # ~8 min
    python3 sunlight1_population.py           # ~10 min
    python3 sunlight1_rigor.py                # ~12 min
    python3 fig_sunlight1_journal.py
    python3 fig_sunlight1_journal2.py

Timings are for a 2022 MacBook. The linear programs are deterministic, so the
computed values reproduce exactly. `sunlight1_population.py` seeds its random
number generator (`random.seed(20260819)`), so the virtual-individual panel is
reproducible too.

## What is computed

A demand reaction `DM_ATP_c` (ATP + H2O -> ADP + Pi + H+) is added and maximised.
The Complex IV reaction (`MAR06914`) is capped at a fraction of the flux it carries
at the unconstrained optimum — 60 per cent for the "dark" state — and that cap is
then relieved. No photon or light term enters any computation in this archive; the
manipulation is relief of a capacity bound, expressed as a single fraction.

Cofactor identities were verified against the metabolite names in the SBML, not
assumed from reaction names:

| Cofactor | Reaction | Chemistry |
| --- | --- | --- |
| riboflavin / FAD | `MAR06911` | FADH2 + ubiquinone <=> FAD + ubiquinol |
| coenzyme Q10 | `MAR06918` | ubiquinol + 2 ferricytochrome c -> ubiquinone + 2 ferrocytochrome c (Complex III) |
| NAD+ | `MAR06921` | NADH + ubiquinone -> NAD+ + ubiquinol (Complex I) |
| copper | `MAR06914` | 4 ferrocytochrome c + O2 -> 4 ferricytochrome c + 2 H2O (Complex IV) |

Reduced costs are computed numerically as the marginal change in the objective per
unit change in a capacity bound (eps = 0.01), rather than read from solver duals,
so the reported values do not depend on the solver's dual conventions.

## Licence

Code released under the MIT Licence. Result files released under CC BY 4.0.
Human-GEM is distributed by its authors under its own licence and is not
redistributed here.
