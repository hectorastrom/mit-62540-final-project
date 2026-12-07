# Potentiostat data

CHI660D exports (`.csv`, with the raw `.bin` where kept). Plots are written to `../plots/<same folder name>/` by `../plot_echem.py`.

## Electrode layout (by pad number)

| Pads | Electrode diameter |
|------|--------------------|
| 1-2  | 10 um              |
| 3-5  | 35 um              |
| 6-8  | 500 um             |

The current layout supersedes `gds/array-v1.py`, which is stale (it still describes 35 um / 500 um electrodes alternating in pairs). Do not infer pad sizes from it.

## Folders

| Folder | Contents |
|--------|----------|
| `1125_pt_deposition_test/` | First Pt deposition test (`Pt run 1`) and SEM photos (`grass_*.png`). |
| `1204_pt_growth_and_eis_tests/` | Pt growth chronoamperometry runs (potential, formic acid vs. none) and EIS setup tests (OCP, connection, 10 mV amplitude). Not yet renamed to the scheme below. |
| `1206_eis_unplated_chip2/` | Chip 2, before growth, EIS on pads 1-8. |
| `1207_eis_chip1_post_growth/` | Chip 1, after growth, EIS on pads 7-8. |

There is no pre-growth scan of chip 1 and no post-growth scan of chip 2, so no pad has a same-chip before/after pair yet.

## File naming (EIS files)

```
{MMDD}_c{chip}_p{pad}_{state}_eis_E{mV}[_{tag}].csv
```

- `state`: `pre` or `post` growth.
- `E{mV}`: Init E from the file header, in mV.
- `tag`: optional. `preE` = Init E set to the pre-growth value instead of the current OCP. `sem` = carried over from the original file name (`chip1_sem_chip_pad_8`); meaning unconfirmed.
