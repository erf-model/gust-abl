# Library_Validation

## Purpose
Wind libraries (`tools/make_gust_case.py` sweeps, `tools/make_gust_library.py`, `tools/gust_library/`) for three
measured sites: Askervein, Bolund and Big Southern Butte. Each library has 36 sectors, 10 degrees wide, centred
on 5, 15, ..., 355 degrees. Each case also has a direct run at every measured direction, on the same mesh. The
case checks two things:
- **RT-13.6.1.** The library blended at a measured direction against the run made at that direction.
- **RT-13.6.2.** The ensemble over a spread of directions and speeds about each measured case, against the masts:
  the share of measurements inside the ensemble's range.
It also records the iterations per sector and per library (PT-13.6.1).

The sectors are centred on 5, 15, ... degrees so that the measured directions fall between sectors: 210 (Askervein),
270 and 90 (Bolund cases 1 and 4) are midway, the blend's hardest point; 239 (Bolund case 3) is 4 degrees and 222
(the Butte) 3 degrees from a sector.

## Files
| File | Role |
|---|---|
| `askervein.yaml` | Askervein: 6 km square, 46.9 m cells (half the `WindNinja2019` deck's resolution), 48 layers from 1 m to 850 m; z0 = 0.03 m; 8.9 m/s at 10 m; 36 sectors and 210 degrees. |
| `bolund.yaml` | Bolund: 600 m square, 3.125 m cells (the `WindNinja2019` decks' spacing), 48 layers from 0.5 m to 120 m; z0 = 0.01 m; 10.9 m/s at 5 m; 36 sectors and 270, 239 and 90 degrees. |
| `butte.yaml` | Big Southern Butte: 10.24 km square on the summit, 128 m cells (as `Sites_128m`), 56 layers from 2 m to 3063 m, STF coordinates; z0 = 0.01 m; 8.3 m/s at 3 m; 36 sectors and 222 degrees. |
| `library_validation.py` | `prepare` (terrain files and masts), `blend` (RT-13.6.1), `ensemble` (RT-13.6.2), `cost` (PT-13.6.1). |

All runs are truly neutral, driven by a log-law inflow turned to each direction (`wind.drive = inflow_only`), in
the recommended setting of `make_gust_case.py` (`model.lee_setting = recommended`: `turb.realizability = 0.309`,
`turb.nut_relax = 0.5`, the near-ground upwind blend at 2.5 terrain heights, length cap 100 m). Every run stops at
GUST's steady verdict.

## Data and acknowledgements
Downloaded by the user (not in the repository), as for `Tests/Real_Terrain/WindNinja2019`:
- **windninja-tools** (N. Wagenbrenner, <https://github.com/nwagenbrenner/windninja-tools>):
  `data/observed_data/points.asc` (the Askervein masts), `data/bolund/Bolund_Measurements.zip` and
  `data/bolund/bolund_hill_extended.tif` (the Bolund masts and 0.25 m terrain), `test_cases/big_butte.asc` (the
  Butte, SRTM 30 m). The repository states no licence, so none of its files is copied here.

In the repository:
- `extern_erf/askervein.txt`, the Askervein terrain (from ERF).
- `Tests/Real_Terrain/WindNinja2019/bsb_obs_1700.csv`: the Big Southern Butte surface wind data of N. Wagenbrenner
  (`bsb.sqlite`, Zenodo, doi:10.5281/zenodo.8226638), 10-min means at 17:00 local on 18 July 2010.

Thanks to Natalie Wagenbrenner, Jason Forthofer, Bret Butler and the USDA Forest Service Missoula Fire Sciences
Laboratory for the windninja-tools data and the Butte measurements; to DTU Wind Energy (Andreas Bechmann, Jakob
Berg and colleagues) for the Bolund measurements and case description; and to P. A. Taylor and H. W. Teunissen
for the Askervein data. Field campaigns: Askervein (Taylor and Teunissen 1987, *Boundary-Layer Meteorol.* 39, 15),
Bolund (Berg et al. 2011, *Boundary-Layer Meteorol.* 141, 219; Bechmann et al. 2011, *Boundary-Layer Meteorol.*
141, 245), Big Southern Butte (Butler et al. 2015, *Atmos. Chem. Phys.* 15, 3785; Forthofer et al. 2014, *Int. J.
Wildland Fire* 23, 969).

`prepare` pads `bolund.xyz` with water (z = 0.75 m, the case description's water level) from |y| = 210 m, where the
terrain file ends, to 330 m, so that a square domain fits. Bolund stands in the fjord there.

## How to run
From any folder, with `WORK` a new folder for the runs:
```bash
python3 <repo>/Tests/Real_Terrain/Library_Validation/library_validation.py prepare <windninja-tools> WORK
```
```bash
cd WORK && for y in askervein bolund butte; do python3 <repo>/tools/make_gust_case.py $y.yaml --strict --set run.executable=<build>/gust; done
```
Then run each case's sweep, one at a time (`run.sh` skips a direction already finished):
```bash
./askervein_library/run.sh
```
Build each library from the 36 sectors only (not the direct runs), at the masts' height:
```bash
python3 <repo>/tools/make_gust_library.py build askervein_library --heights 10 --directions 5 15 25 ... 355
```
(Bolund `--heights 5`, the Butte `--heights 3`.) Then:
```bash
python3 <repo>/Tests/Real_Terrain/Library_Validation/library_validation.py blend WORK
```
```bash
python3 <repo>/Tests/Real_Terrain/Library_Validation/library_validation.py ensemble WORK --out WORK
```
```bash
python3 <repo>/Tests/Real_Terrain/Library_Validation/library_validation.py cost WORK
```

## Expected Results
### Targets, set before the runs
- **RT-13.6.1.** Both fields are scaled so that the speed at an upstream point (1800 m, 180 m and 3000 m from the
  domain centre towards the wind, for Askervein, Bolund and the Butte) equals the case's inflow speed. Pass: the
  RMS of the speed difference, blend minus direct run, is at most 2 % of the inflow speed at the masts and at most
  2 % over the interior columns (4 columns next to each lateral face left out). The largest difference and the
  counts of columns with |ΔS| above 0.25, 0.5 and 1 m/s are reported, not checked.
- **RT-13.6.2.** Members: the measured direction −15 to +15 degrees in steps of 5, each at 0.9, 1.0 and 1.1 times
  the inflow speed (scaled at the upstream point of the member's own direction), equal weights. Reported, not
  checked: at each mast the range (lowest to highest member speed), the share of measured speeds inside it, with
  the direction spread alone and with direction and speed, and the RMS error of the central member.
- **PT-13.6.1.** Iterations per sector (minimum, median, largest) and for each library, on 4 ranks.

### Results
To be filled from the runs.

## CTest
None: the sweeps take hours on a laptop. `library_validation.py` reads finished runs only.
