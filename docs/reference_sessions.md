# Reference sessions

Probes to process before releasing a change to a processing step, a dependency or the image
(see [maintenance.md](maintenance.md#reference-session-regression-check)). Two kinds: stable recordings
(little drift; differences come from the change itself) and recordings with large drift (stress the motion
correction). These are the recordings used for the 2026 sorting comparisons.

| row for the inputs file | kind | drift (rigid, DREDge) |
|---|---|---|
| `AB127/AB127_20240821_103757/Ephys 2` | stable | < 5 µm |
| `AB147/AB147_20241212_151234/Ephys 3` | stable | < 5 µm |
| `AB154/AB154_20250205_172319/Ephys 1` | stable | < 5 µm |
| `AB142/AB142_20241128_113227/Ephys 0` | large drift | see the 2026 workshop config |
| `MH023/MH023_20250316_110814/Ephys 1` | large drift | see the 2026 workshop config |
| `MH070/MH070_20260121_140848/Ephys 1` | large drift (stimulation artefacts) | see the 2026 workshop config |

## Results per release

Fill one block per release: version, image, config, and per probe the number of units by Bombcell label
and the fraction matched to the previous release's sorting.

| release | probe | units (good / mua / noise / non-soma) | matched to previous |
|---|---|---|---|
| 0.2.0 | | | |
