# Identify a local US ISRM file

The InMAP developers [repaired the sulfur conversions in 2021](https://github.com/spatialmodel/inmap/releases/tag/v1.8.0). An executable update cannot by itself update a downloaded matrix. To identify your file, keep `check_isrm.py` and `isrm_signatures.json` together. No web service, account, package installation or extraction is needed.

```sh
python3 -B check_isrm.py "/path/to/isrm_v1.2.2.zarr.zip"
python3 -B check_isrm.py "/path/to/isrm_v1.2.1.ncf"
python3 -B check_isrm.py "/path/to/marginal_values_updated_110819.csv"
```

Use Python 3.14 or later for compressed Zarr. Python 3.11 or later suffices for the other paths. Supply a trusted local file or directory. The command makes no network requests and writes nothing. Prepackaged results and scripts that rescale inputs require separate checks.

| Output | What to do |
|---|---|
| `legacy-match` | The inspected values match the historical release. Check which species you use and whether a separate adjustment is already applied. |
| `K-scaled-match` | Sulfur values match the historical values multiplied by K. Check provenance before any further change. |
| `inconclusive` | Check layout, units, rounding, geometry, file version and preprocessing. Do not infer a repair from a mismatch. |

Exit status 0 indicates either recognized result. Exit status 2 includes an unrecognized or unreadable input. K is the exact ratio 57,675,864,964 / 25,651,545,921. A match identifies data values. It cannot identify the software used to generate them or validate environmental predictions.

## Coverage and failure cases

- **[1.2.2 Zarr](https://zenodo.org/records/24700161)**. Supply the original ZIP or a Zarr v2 root with pSO4 and PrimaryPM25. The checker expects little-endian float32, C order, shape (3, 52411, 52411), chunks (1, 5, 52411), the original Blosc Zstandard encoding or uncompressed bytes. It checks 93 complete rows of each species. At each of the three heights, zero-based blocks start at 0, 5505, 13100, 26205, 39295, 47170 and 52410. Each has five sources except the last, which has one. SHA-256 covers all 52,411 receptors including signs and zeros. Primary PM must be unchanged. The sulfur probes must match one coherent multiplication convention across all blocks, allowing single or double precision arithmetic before float32 storage.
- **[1.2.1 NetCDF](https://zenodo.org/records/2589760)**. An unpacked CDF-1 or CDF-2 file with the named fixed-size float variables uses the same sample. The sole-member historical ZIP with isrm_v1.2.1.ncf is instead identified by its published length and MD5, used solely as an archive identifier. This streams all 12.5 GB. For a repackaged archive, try the unpacked matrix.
- **[Split NetCDF](https://zenodo.org/records/12571935)**. Give the directory with pSO4L0.nc through pSO4L2.nc and PrimaryPM25L0.nc through PrimaryPM25L2.nc, or matching .nc.zip files. Only the first five source rows per layer are checked. Those boundary rows can repeat.
- **[Marginal values](https://zenodo.org/records/3590127)**. Supply a CSV or a ZIP with one CSV. All 52,411 ordered cell IDs, projected W/E/S/N bounds and three heights of SO2 and PM2.5 marginal mortality (MM) and damage (MD) are checked as parsed binary64 values. Both kinds of sulfur columns must match. The population exposure columns, other pollutants and original raw rows are outside this test.

Changes outside the sample, exchanges of identical rows and adjustments made later are invisible. Other geometries, incomplete records, changed precision, independent recalibration, mixed conventions, common unit conversions and different valuations can be inconclusive. NetCDF4 is unsupported. Testing used both marginal archives, current raw byte ranges, historical split-file ranges, virtual full-size NetCDF offsets and deliberately altered values. We did not test a full unpacked historical production matrix or stream the entire historical ZIP. [Rebuild checks](rebuild.py) independently compare public probes with the signatures.

For a consequential decision, preserve the original inputs and compare both arithmetic conventions before making an atmospheric modeling choice. Pure primary particle contrasts are unchanged.
