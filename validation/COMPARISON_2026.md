# Comparison with Sela, Cheng and Sun (2026)

Fresh comparison on 28 November 2026, using Hyperphonon browser geometry version 1.1.0.

Follow-up: the [fit-sensitivity study](FIT_SENSITIVITY.md) varies the unavailable moment-error profile and interval conventions. It finds a conditional match to the printed gap and interval under calibrated absolute-error assumptions; the qualification and predictive checks are included in that report.

The face-centered construction produces the requested open central polygon and passes independent geometry and mechanics checks. It does **not** materially improve agreement with the paper's bulk gap or resolve the discrepancy between the paper's stated frequency cutoff and the mode-fraction cutoff in the inspected public code.

## Reference and fixed comparison rules

D. Sela, N. Cheng and K. Sun, “Failure of the Goldstone theorem for vector fields and boundary-mode proliferation in hyperbolic lattices,” *Physical Review B* **114**, L260302 (2026), DOI [10.1103/bwkk-3l92](https://doi.org/10.1103/bwkk-3l92). We inspected pages 2–4 of the final published main article supplied in the project, including its Eq. (8) and the finite-mode-fraction discussion. The [arXiv v1 main text and appended supplement](https://arxiv.org/html/2511.16328v1) were inspected separately for the moment and weighting equations. Final journal supplemental data and the authors' raw final figure arrays were not available for this comparison.

The main paper quotes a bulk frequency gap 0.795 ± 0.004, with unit k and m, obtained using moments through order 15, E0 = 9.1984, ratios n = 8,…,15 and a degree-two fit. Its finite-patch discussion gives a limiting below-gap fraction of 5–6%.

The inspected [public dynamical-matrix script](https://github.com/danielsela42/HyperbolicLattices-BoundaryModes-and-DOS/blob/6f0c1764c7ad84a511d4be929996e3a86df99edc/tilings_37_73/dynamical_matrix.py), pinned to commit `6f0c1764c7ad84a511d4be929996e3a86df99edc`, sets `gap = 0.0836` and counts eigenvalues of CᵀC below that number. Its [generator](https://github.com/danielsela42/HyperbolicLattices-BoundaryModes-and-DOS/blob/6f0c1764c7ad84a511d4be929996e3a86df99edc/tilings_37_73/generate_37.py) starts from a central vertex with seven neighbors. These code facts were freshly retrieved and read; this public revision has not been established as the exact source of the final journal figures.

The thresholds have different meanings: at k = m = 1, E = ω². Therefore ω < 0.795 means **E < 0.632025**, whereas E < 0.0836 means **ω < 0.289137**. Both are tested explicitly; neither is substituted for the other.

Both families use the same {3,7} tiling, geodesic central springs, k = m = 1, eta = 0, free boundaries, and graph-distance growth. Face-centered growth starts from the three vertices of a central triangle. Each family uses its own well-defined shell construction, so equal layer numbers have different site counts.

## Eight-layer results

| Construction | Sites N | Bulk ω, equal weights | Bulk ω, relative-error weights | Fraction below ω=0.795 | Fraction below E=0.0836 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Vertex | 11,173 | 0.789923143 | 0.796830525 | 14.785644% | 5.575942% |
| Face | 17,328 | 0.789923143 | 0.796830525 | 14.782433% | 5.574792% |

The two gap estimates are unchanged by centering within approximately 7×10⁻¹⁵. Equal-weight fitting gives a frequency about 0.64% below the printed central value; the illustrative relative-error fit gives a value about 0.23% above it. The choice of fit weights has a much larger effect than the choice of lattice center. Neither weighting rule reproduces all of the paper's printed fit values and uncertainties; the authors' original moment errors and final weights were unavailable.

The mode fraction at the published frequency cutoff changes by only about **0.00321 percentage points** between the eight-layer families, remaining near **14.8%**. The lower energy cutoff gives **5.57%** in both families, consistent with the paper's quoted 5–6% range. These observations preserve the previously identified cutoff discrepancy. They do not establish that the journal article is wrong or that this public script generated the final figure.

![Comparison of the two cutoff conventions](paper-comparison.png)

## Bulk moments and boundary checks

For the vertex-centered patch we take the two-component local trace at the central site. For the face-centered patch we average that trace over the three central-triangle vertices. The empty center of a face is not a displacement coordinate.

At eight layers, the maximum relative difference of raw local moments through order 15 is **4.64×10⁻¹⁶**; the maximum absolute difference of shifted moments is **1.67×10⁻¹⁶**. This confirms that the safe-order bulk observable is independent of the two finite terminations. The local environments are related by isometries of the same infinite lattice.

We compared seven and eight layers separately. Moments through order 14 agree exactly in the evaluated floating-point recurrences for both families. At order 15 the free-boundary modification first appears: the relative raw-moment change is 9.21×10⁻¹⁰ for the vertex-centered patch and 6.33×10⁻¹⁰ for the face-centered patch. The reported bulk comparison therefore uses eight layers, rather than treating the seven-layer fifteenth moment as strictly boundary independent.

The closed-walk reason is that the first coordination-deficient sites are eight graph hops from the selected seed sites in an eight-layer patch. Altered free-boundary diagonal stiffness can first contribute after eight outward hops, one diagonal step, and eight inward hops, at order 17. Orders through 15 are safe here. This argument applies to the nearest-neighbor central-force benchmark; angular springs require a different support analysis.

## Finite-size counts

All fractions below use strict eigenvalue inequalities and denominator **2N**, including the three rigid modes. The CSV additionally records counts excluding those three modes, both with denominator 2N and with denominator 2N−3. This small normalization change does not reconcile 14.8% with 5–6%.

| Center | Layers | N | Count below ω=0.795 | Fraction | Count below E=0.0836 | Fraction |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| vertex | 1 | 8 | 5 | 31.250000% | 3 | 18.750000% |
| vertex | 2 | 29 | 11 | 18.965517% | 5 | 8.620690% |
| vertex | 3 | 85 | 27 | 15.882353% | 11 | 6.470588% |
| vertex | 4 | 232 | 70 | 15.086207% | 27 | 5.818966% |
| vertex | 5 | 617 | 185 | 14.991896% | 70 | 5.672609% |
| vertex | 6 | 1,625 | 483 | 14.861538% | 182 | 5.600000% |
| vertex | 7 | 4,264 | 1261 | 14.786585% | 476 | 5.581614% |
| vertex | 8 | 11,173 | 3304 | 14.785644% | 1246 | 5.575942% |
| face | 1 | 15 | 7 | 23.333333% | 3 | 10.000000% |
| face | 2 | 48 | 17 | 17.708333% | 7 | 7.291667% |
| face | 3 | 135 | 42 | 15.555556% | 15 | 5.555556% |
| face | 4 | 363 | 109 | 15.013774% | 41 | 5.647383% |
| face | 5 | 960 | 285 | 14.843750% | 108 | 5.625000% |
| face | 6 | 2,523 | 747 | 14.803805% | 282 | 5.588585% |
| face | 7 | 6,615 | 1957 | 14.792139% | 738 | 5.578231% |
| face | 8 | 17,328 | 5123 | 14.782433% | 1932 | 5.574792% |

For N ≤ 400, complete dense diagonalization was compared with the sparse inertia counts. Larger systems were counted with symmetric sparse factorization of K−E I: row and column permutations were required to match before signs of the factor diagonal were used. Every count was repeated at thresholds shifted by ±10⁻⁹ in squared-frequency units, and both counts agreed. The maximum patch has 17,328 sites and 34,656 displacement coordinates. Full large-system eigenvectors were not computed.

No fit of an asymptotic boundary fraction is claimed from this sequence. The measured seven- and eight-layer values demonstrate that changing the central seed does not remove the discrepancy at the tested sizes.

## Geometry and implementation validation

All 47 automated tests pass, including 16 frozen Python/NumPy spectral comparisons (eight existing cases and eight new, independently selected face-centered patches). New geometry checks cover regular open central polygons, correct degrees, connectivity, unique sites and bonds, no nonincident bond crossings, regular bounded faces, Euler's formula, projection Jacobians, and actual Poincaré SVG arc geometry. The largest squared-frequency difference in the eight new independent comparisons is less than 2×10⁻¹⁴.

The original Python application and source archives were left unchanged. The optional benchmark utility in this website folder independently assembles a sparse central-force matrix from the website's generated positions and edges. It is separate from the Python Hyperphonon program. The website still limits calculations to 420 sites; the larger runs were performed offline using Node and SciPy.

A static rendering of the exported SVG was inspected to check the central polygon. Interactive browser preview and click-driven downloads remained unavailable in this execution environment.

## Reproduce and inspect the data

From `hyperphonon-site/`, with Node.js, Python 3.9+, NumPy, SciPy, and Matplotlib available:

```sh
npm test
node validation/prepare-2026-patches.mjs /tmp/hyperphonon-2026-patches.json
python3 validation/compare_2026.py /tmp/hyperphonon-2026-patches.json --out validation/results
```

Patch generation for these large tests checks every pair of nonincident bonds for crossings and can take longer than the browser-size examples. Sparse counts can also take several minutes. No changes to the original Python project are needed.

Data files:

- [Full comparison and settings](results/comparison-2026.json)
- [Finite-size counts and normalization variants](results/mode-fractions.csv)
- [Raw and shifted local moments](results/local-moments.csv)
- [Fitted parameters and conditional fit intervals](results/bulk-fits.csv)

The stored 99% intervals are residual-scaled Student-t intervals conditional on the chosen polynomial and diagonal weighting rule. They are not calibrated uncertainty bounds for the infinite-volume spectral edge. Cross-correlations of ratios, unknown author uncertainty inputs, and finite-order extrapolation bias are not resolved by this benchmark.
