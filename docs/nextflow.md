# Would Nextflow help? (assessment, December 2026)

## What Nextflow is

[Nextflow](https://www.nextflow.io/) is a workflow manager: you describe a pipeline as *processes* (one
command each, with declared input and output files) connected by *channels*, and Nextflow schedules them.
It is widely used in genomics (the [nf-core](https://nf-co.re/) community maintains ~100 pipelines) and also
in electrophysiology: the Allen Institute for Neural Dynamics runs its SpikeInterface-based sorting pipeline
([aind-ephys-pipeline](https://github.com/AllenNeuralDynamics/aind-ephys-pipeline)) with Nextflow, on SLURM
and in the cloud.

What it provides:

| feature | meaning here |
|---|---|
| executors | the same pipeline runs locally, on SLURM (Kuma, Jed) or in the cloud; Nextflow submits the jobs itself |
| per-process resources and containers | e.g. sorting on an H100 with 16 CPUs, Bombcell / C_Waves on a CPU partition, each in its image |
| resume (`-resume`) | after a failure, only the failed and downstream tasks rerun (results are cached by input hash) |
| retries | automatic resubmission, e.g. with more memory or walltime |
| file staging | inputs copied in, outputs published (`publishDir`) to a final location |
| reports | timeline, resource usage and trace per task (useful for cost estimates) |

## How this pipeline maps onto it

The per-session work is a linear chain (CatGT -> motion -> sorting -> Bombcell -> TPrime -> C_Waves ->
metrics -> IBL), already exposed as one command with `--steps`. A Nextflow version would be a thin wrapper:

```groovy
process SORT {                       // GPU part
    label 'gpu'                      // -> partition h100, --gres gpu:1, 16 CPUs (nextflow.config)
    input:  tuple val(session), val(probes)
    output: tuple val(session), val(probes)
    script: "ephys-preprocess --session ${session} --probes ${probes} --config ${params.config} --steps catgt,motion,sorter"
}
process POSTPROCESS {                // CPU part
    label 'cpu'
    input:  tuple val(session), val(probes)
    script: "ephys-preprocess --session ${session} --probes ${probes} --config ${params.config} --steps bombcell,tprime,cwaves,waveform_metrics,ibl_conversion"
}
workflow { Channel.fromPath(params.inputs).splitText()... | SYNC_IN | SORT | POSTPROCESS | SYNC_OUT }
```

The obstacle: every step writes into the same session folder tree, in place. Nextflow's caching and resume
assume each process reads declared files and writes new ones into its own work directory. With in-place
outputs the processes have to pass folder paths as plain values, so Nextflow cannot see or cache the files
and `-resume` degrades to "rerun the failed session". Getting real caching would mean restructuring each
step's inputs and outputs (a large change for the sorter, Bombcell and TPrime, which read each other's files
from fixed relative paths).

## Recommendation: not now

What Nextflow would bring that matters for this lab is already covered by `hpc/` at a fraction of the
complexity:

| need | without Nextflow (implemented) |
|---|---|
| fetch -> process -> copy back as one chain | `submit.sh --sync-in ... --sync-out` (SLURM dependencies) |
| GPU steps on GPU nodes, CPU steps elsewhere | `submit.sh --two-stage` (two arrays, `aftercorr`) |
| freeze the exact settings of a run | run folder with config tree, inputs, versions, image hash |
| know what failed and rerun only that | `status.sh` -> `failed_inputs.txt` -> resubmit |
| reproducible software | one pinned image, provenance per session |

and it would add a second language (Groovy DSL), a Java runtime on the login nodes, a work directory that
holds copies or links of every intermediate file (quota), and one more tool to keep working.

Reconsider when one of these becomes true:

- several labs or many users run the pipeline with different clusters or the cloud;
- steps become many and branch (several sorters in parallel, LFP and AP branches, per-probe fan-out with
  merge steps), where hand-written SLURM dependencies get fragile;
- the steps are refactored to write their outputs to their own folders (then caching and resume work), or
  the AIND pipeline is adopted as a whole.

A sensible intermediate step, if wanted: keep `ephys-preprocess` as the unit of work and try the two-process
wrapper above on a test batch; it needs no change to the package.
