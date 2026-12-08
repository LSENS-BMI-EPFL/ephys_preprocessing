# Outputs

For a session `<mouse>_<YYYYMMDD>_<HHMMSS>` with SpikeGLX run `<run>` (e.g. `AB131_g0`), everything is
written under `<output_path>/<mouse>/<session>/Ephys/`:

```
Ephys/
├── pipeline_provenance/run_<time>.yaml        what ran: steps, probes, git version, package versions,
│                                              image + sha256, SLURM job, full resolved config
└── catgt_<run>/
    ├── <run>_tcat.nidq.xa_<ch>_0.txt, ...     NIDQ event edges (CatGT -xa / -xia)
    ├── sync_event_times/                      event times on the reference probe clock (TPrime):
    │                                          trial_start_times.txt, cam0/cam1_frame_times.txt, ...
    └── <run>_imec<N>/
        ├── <run>_tcat[_corrected].imec<N>.ap.bin/.meta, .lf.bin/.meta, *.xd_*_6_500.txt (sync edges)
        ├── <motion preset>/motion/            motion estimate (motion, peaks, peak_locations) + figures
        ├── preprocess/                        drift-corrected traces cached for the sorter (large; not
        │                                      copied to the NAS by default)
        ├── <run>_imec<N>_kilosort4_spike_times_sec_sync.npy   spike times on the reference clock
        └── kilosort4/
            ├── sorter_output/                 Kilosort 4 (spike_times.npy, spike_clusters.npy, templates, params.py, ...)
            │   ├── cluster_bc_unitType.tsv    Bombcell label per unit
            │   ├── cluster_info.tsv           unit table for Phy
            │   ├── bombcell/                  quality metrics (templates._bc_qMetrics.parquet, ...)
            │   └── cwaves/                    mean waveforms + waveform_metrics.csv
            └── ibl_format/                    files for the IBL alignment GUI (+ xyz_picks.json from the anatomy tracks)
```

## What downstream code reads

- **NWB conversion** ([NWB_converter](https://github.com/LSENS-BMI-EPFL/NWB_converter), KS4 converter):
  `kilosort4/sorter_output/{spike_times,spike_clusters}.npy`, `cluster_bc_unitType.tsv`, Bombcell metrics,
  `cwaves/waveform_metrics.csv`, the `*_spike_times_sec_sync.npy` file, `sync_event_times/`, and the
  probe's **CatGT-level** `<run>_imec<N>/ibl_format/channel_locations.json`. The IBL alignment GUI writes
  `channel_locations.json` inside `kilosort4/ibl_format/`: copy it one level up (to `<run>_imec<N>/ibl_format/`)
  after aligning, and check it is the right probe (wrong-probe copies happened).
- **Drift tests** (stable-unit criteria): `<motion preset>/motion/` of each probe.
- **Phy**: `phy template-gui kilosort4/sorter_output/params.py` (edit `dat_path` in `params.py` to see raw traces).

## Provenance

Every run adds a `pipeline_provenance/run_<time>.yaml`; nothing is overwritten. To know which code and
settings produced a sorting, take the latest record whose `steps` include `sorter` and whose time precedes
the sorter folder's modification time. Results from before version 0.2.0 have no record: their settings are in
the frozen configs of the run (`config/config_snapshots/` on Kuma) and in `config/examples/kuma_as_run_2026.yaml`.
