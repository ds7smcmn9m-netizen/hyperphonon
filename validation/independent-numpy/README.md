# Independent NumPy/SciPy implementation

These scripts were written from the Methods section of the manuscript, without
reference to the Hyperphonon source. They are the second implementation quoted
in Sec. S8 of the Supplementary Material and the origin of
`tests/independent-reference.json`.

Run them from this folder (Python 3.10+, NumPy, SciPy, Matplotlib):

| Script | What it computes | Output |
| --- | --- | --- |
| `hp.py`, `hpg.py` | Patch construction, compatibility and angular matrices, rigid motions (`hpg.py` also handles Euclidean tilings) | — |
| `check1.py` | Patch sizes, rigid-motion residuals, finite-difference check of the derivatives | `check1.json` |
| `check2.py` | {7,3} spectra, selective reinforcement, boundary sweep, overlaps, sensitivity, η exponents, {8,3} | `check2.json` |
| `check3.py` | {3,7} threshold counts and local-moment edge estimates with angular springs | `check3.json` |
| `check5.py` | Boundary sweeps of {6,3} and {7,3} with identical analysis (about 4 minutes) | `check5.json` |
| `big.py` | Six- to eight-layer {7,3} patches by sparse shift-invert | `big.json` |
| `oct.py` | {8,3} patches with 361 and 1369 sites | `oct.json` |
| `figdata.py`, `figdata37.py` | Fine β grid, spectral flow and six-stiffness {3,7} counts for the figures | `figdata*.json` |
| `fig1.py`, `fig2.py`, `figs.py` | Figures 1–4, 6 and S4 of the manuscript, written to `out/` | PNG |

`lib2g.py` holds the shared helpers (stiffness assembly, frequency windows,
multiplets). `dis.json` is the seeded disorder ensemble exported from the site
(`disorderEnsemble`, seeds 1–12) and is read by `fig2.py`. The JSON files in
this folder are the outputs of the runs used for the manuscript.
