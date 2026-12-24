# Sulfur units in the US InMAP source–receptor matrix

**The InMAP developers [repaired two sulfur conversions](https://github.com/spatialmodel/inmap/pull/95) in [version 1.8.0 in 2021](https://github.com/spatialmodel/inmap/releases/tag/v1.8.0).** They also [documented continuity of the response values](https://github.com/EarthSciML/isrm.esm/commit/ccf359be) during the later store update. Updating software leaves previously calculated coefficients in circulation.

This audit tests the US ISRM distributed as 1.2.2 and its predecessors. It provides a local file identifier and shows how four published applications and one tutorial respond to a change in the sulfur mass convention. It does not show that any conclusion of those studies is wrong.

[Read the short paper](paper.pdf) · [Identify your file](DETECTOR.md) · [Sources and terms](SOURCES.md) · [Cite this work](CITATION.cff)

`paper.pdf` is the readable version of the paper. `paper.html` is its source, with no scripts or remote assets.

## Reproduce in one command

From the repository root with Python 3.11 or later, run

```sh
python3 -B reproduce.py
```

This offline command needs only the standard library. It checks the one-mole calculation, six physical budget ratios, two EPA comparisons, 12 fuel comparisons and all five examples below. It runs tests including a negative emissions contrast, mixed matrix conventions and missing data. It takes seconds on a typical laptop. It uses **calculated intermediate values** in [data](data), plus individual cited numbers. It does not download papers, rerun a transport model or inspect a matrix on your computer.

## Check a matrix you use

Keep `check_isrm.py` beside `isrm_signatures.json`. For a compressed Zarr copy use Python 3.14 or later.

```sh
python3 -B check_isrm.py "/path/to/isrm_v1.2.2.zarr.zip"
```

- **legacy-match** means the checked values match the distributed historical values. Check any adjustments in your analysis code.
- **K-scaled-match** identifies the tested sulfur values multiplied by K with unchanged primary controls. Avoid applying the same factor twice.
- **inconclusive** means the checker cannot identify this input. It gives no evidence for or against a repair.

The program only reads the file. It also understands selected NetCDF layouts and marginal tables. The standard raw matrix check samples 93 source rows for each of two species. It cannot detect changes outside the sample. See [coverage, formats and exit codes](DETECTOR.md).

## What changes in the arithmetic?

The public US coefficients very likely retain the earlier sulfur response. Holding linear transfer fixed gives **K = 2.2484362206** for secondary sulfate from gas SO₂. For a linear result, add (K − 1) times its isolated sulfur contribution. For a nonlinear calculation, change the receptor concentrations before evaluating the response. Check release heights and empirical adjustments first.

| Application | What is reproduced | Conditional result |
|---|---|---|
| [Traffic, PNAS 2021](https://doi.org/10.1073/pnas.2107402118) | Fixed 2017 marginal rates and emissions, including refuelling. The baseline rounds to the reported 19,800. | Modeled count 19,844.84 → 20,015.89 (+0.862%). |
| [Official tutorial, 2022](https://inmap.run/blog/2022/12/15/tutorial/) | Displayed example receptor only | Total PM 0.000182 → about 0.000259 μg/m³. No national extrapolation. |
| [Point sources, 2025](https://doi.org/10.1007/s10640-024-00946-y) | Mean SO₂ benefit per study ton in the illustrated unit, 2017 dollars | $27,500 → $61,832. It passes primary PM but stays below the illustrated control cost, so the study's choice for this unit is unchanged. |
| [Biorefineries, 2025](https://doi.org/10.1021/acs.est.4c12920) | Twelve cases and two response functions. Ground release and demographic adjustments are inferred. | Iowa health-cost gap between 2 and 3A narrows from $0.229 to $0.024 per 1,000 MJ under the first function. Order unchanged, and the five multi-input cases keep a net health benefit. |
| [Regional exposure, 2026](https://doi.org/10.1126/sciadv.aed7425) | Southern coal SO₂ disparity alone, 2002 and 2019 | 0.24 and 0.02 become about 0.540 and 0.045 μg/m³. Both relative disparities stay 10%. An independent estimate in the study's Table S2 (0.20 and 0.01) is closer to the published values. |

## Limits

The change **worsened** agreement with two EPA model contrasts. Across 12 fuel contrasts, eight worsened, one improved, two depended on release height and one was unchanged. They are simulations with mixed emissions. Neither convention has been shown to be more accurate in nature. Published evidence points in both directions: [Gallagher et al. (2023)](https://doi.org/10.1029/2023GH000788) reported InMAP sulfate about 48% below US monitors, in runs whose conversion we did not establish. The two outputs need not bracket reality. These calculations supply no new health or damage estimate and no recommendation to replace operational coefficients.

The exact production build and downstream working copies are unavailable. A separately calibrated matrix, a regional regeneration or a different input mass basis needs its own check. We did not recompute a national policy optimum. Only the original Figure 3 grouping in the [2019 study](https://doi.org/10.1073/pnas.1816102116) changes the largest contribution among the four groupings examined in the paper.

## Optional reconstruction from public sources

Read [the source terms](SOURCES.md) first, including the noncommercial terms on one supplement. No third-party files are bundled. The extended checks need Python 3.14, NumPy and pypdf. In a Python environment with the packages in [requirements.txt](requirements.txt), run

```sh
python3 -B rebuild.py --fetch
```

This verifies the tagged source declarations, downloads selected byte ranges rather than a full matrix, checks both historical marginal tables against the signatures, reads the four papers and the tutorial inputs, and recomputes the five examples. It also checks the 2019 component sum. The base inputs occupy about 81 MB. Requests use HTTPS GET only. Files are verified against [sources.json](sources.json) before use. Use `--cache DIRECTORY` for a different input location. Omit `--fetch` for an existing cache. Add `--output regenerated` to write new traffic and biorefinery CSVs for comparison. A changed input stops the rebuild.

For the slower physical experiments, run any one of the following on a little-endian POSIX system. The budget uses a C compiler. These optional experiments are separate from the quick check. They require additional downloads and can take longer than five minutes.

```sh
python3 -B extra.py budget --fetch
python3 -B extra.py epa --fetch
python3 -B extra.py wrf --fetch
```

The last two use about 119 MB and 500 MB of additional public inputs, respectively. The budget experiment uses about 38 MB of additional grid fields. All three compare their computed outputs with the distributed analysis summaries. A separate unsuccessful spatial-correlation test is retained as summary values only. [download.py](download.py) can verify a cache separately. Python assertions must stay enabled for the extended checks.

## Authorship, review and license

GitHub user **dIHlHIb**. The derivation, programs and text were produced with heavy use of AI systems. Separate AI reviews re-derived the unit conversion and recomputed the main numbers. No human expert or journal has reviewed this audit.

Code is MIT licensed. Original text and analysis outputs are CC BY 4.0. See [LICENSE](LICENSE) and [source-specific attribution and limits](SOURCES.md).
