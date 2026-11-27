# Intermediate Band Screening

A script that screens **binary compounds** in the [Materials Project](https://materialsproject.org) database for **narrow intermediate bands (IBs)** — partially filled bands inside the band gap near the Fermi level.

Such materials are interesting for intermediate-band solar cells and for band-structure engineering in general.

## What it does

1. Queries the Materials Project for stable (or near-stable) binary materials with a band gap up to `MAX_BAND_GAP`.
2. Filters out compounds containing radioactive elements.
3. Downloads the density of states (DOS) for each candidate.
4. Identifies local maxima that are:
   - within ±0.5 eV of the Fermi level,
   - isolated (DOS drops to near zero on both sides),
   - narrow (FWHM ≤ `MAX_BANDWIDTH`),
   - inside the energy window `(-3.0, 3.0)` eV relative to E_F.
5. Keeps materials that show **exactly one** such band and writes them to `intermediate_band.csv`.

## Requirements

- Python 3.9+
- A free Materials Project API key: <https://materialsproject.org/api>

## Install

```bash
git clone https://github.com/<your-username>/intermediate-band-screening.git
cd intermediate-band-screening
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

## Usage

```bash
export MP_API_KEY="your_api_key_here"
python intermediate_bands.py
```

On Windows (PowerShell):

```powershell
$env:MP_API_KEY = "your_api_key_here"
python intermediate_bands.py
```

Output: `intermediate_band.csv` with columns

| column | meaning |
| --- | --- |
| `material_id` | Materials Project ID (e.g. `mp-1234`) |
| `formula` | chemical formula |
| `band_gap` | DFT band gap (eV) |
| `energy_above_hull` | stability metric (eV/atom) |
| `elements` | elements joined by `-` |
| `band_center_energy` | peak position relative to E_F (eV) |
| `band_width` | FWHM of the peak (eV) |
| `peak_density` | DOS value at the peak |

## Tuning

All parameters are constants at the top of the file:

| constant | default | meaning |
| --- | --- | --- |
| `MAX_BAND_GAP` | 3.0 | max band gap in eV |
| `NUM_ELEMENTS` | 2 | number of elements (2 = binary) |
| `ENERGY_WINDOW` | (-3.0, 3.0) | energy window relative to E_F |
| `MAX_BANDWIDTH` | 1.0 | max FWHM of an intermediate band (eV) |
| `DOS_THRESHOLD_FACTOR` | 0.05 | peak height threshold, fraction of max DOS |
| `MAX_E_ABOVE_HULL` | 0.1 | max energy above hull (eV/atom) |
| `SMOOTH_SIGMA` | 1.0 | Gaussian smoothing applied to DOS |

> The query is capped at the first 100 results (`[:100]`). Remove or raise that slice for a full scan — it will take much longer and use more API quota.

## Notes / limitations

- Peak detection on a smeared DOS is heuristic; results are candidates for further inspection, not a definitive classification.
- Only the total DOS is used; no orbital-projected analysis.
- Materials Project data is DFT (PBE/GGA+U), so band gaps are typically underestimated.

## License

MIT — see [LICENSE](LICENSE).
