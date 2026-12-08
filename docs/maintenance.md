# Maintaining the pipeline

## Branches

- `main` is what runs. It only changes through pull requests that pass CI.
- One short-lived branch per change (`fix-tprime-probe-order`, `catgt-args-np2`), merged and deleted.
- **No branch per machine** (local vs. HPC): machine differences are settings, not code. They live in
  `hpc/sites/<site>.env` (paths, partitions, image) and in configs inheriting from `config/default.yaml`.
  A long-lived branch per machine drifts away from `main` (that is how the 2026 Kuma copy, the local copy
  and GitHub ended up with three different versions).
- Never edit code directly on a cluster checkout: commit on a branch, push, `git pull` on the cluster. For a
  quick test of uncommitted code, push a branch and check it out on the cluster.

Recommended GitHub settings (Settings -> Branches -> branch protection for `main`): require a pull request,
require the `CI` check, no force-push.

## Versions, changelog, releases

- Version numbers follow [SemVer](https://semver.org/): MAJOR when outputs or the config format change
  incompatibly, MINOR for new steps or options, PATCH for fixes.
- Every pull request that changes behaviour adds a line to `CHANGELOG.md` under *Unreleased*.
- To release: move the *Unreleased* lines under a new version heading with the date, set the same version in
  `pyproject.toml`, merge, then tag and push the tag:

  ```bash
  git tag -a v0.2.1 -m "v0.2.1" && git push origin v0.2.1
  ```

  The tag triggers `.github/workflows/container.yml`, which builds and publishes
  `ghcr.io/lsens-bmi-epfl/ephys-pipeline:0.2.1`. Optionally create a GitHub Release from the tag (paste the
  changelog section).
- Record in your analysis notes which version (tag or `git describe`) and image processed a dataset; the
  provenance file in each session has both.

## Checks

| check | when | what |
|---|---|---|
| CI (`.github/workflows/ci.yml`) | every push / pull request | ruff (errors only), pytest (configs, CLI, output checks; no data), shellcheck |
| pre-commit (optional) | every local commit | `pip install pre-commit && pre-commit install`; same checks plus whitespace / YAML |
| reference session | before a release that touches processing or the image | see below |

### Reference-session regression check

Unit tests cannot cover sorting. Before releasing a change to a processing step, a dependency or the image,
process one or two reference sessions with the old and the new version (same config, `--steps` as needed) and
compare:

- number of units per Bombcell label and per probe;
- unit matching between the two sortings (`spikeinterface.comparison.compare_two_sorters`, fraction of units
  matched with agreement > 0.5);
- event counts in `sync_event_times/` and the TPrime-synchronised spike times (identical unless TPrime or
  CatGT changed).

Keep the reference sessions and the numbers of the last release in `docs/reference_sessions.md`.

## Documentation

The docs live in `docs/` in the repository rather than in the GitHub wiki: they are versioned with the code,
reviewed in the same pull request as the change they describe, and a tag's docs match that tag's code. If a
website is wanted later, GitHub Pages can render `docs/` (e.g. with MkDocs) without moving the files.

## Updating dependencies and tools

See [container/README.md](../container/README.md): change the pin, build, check, run the reference session,
changelog, tag. Upgrading Bombcell: check whether `container/patch_bombcell.py` still applies (the build
fails if it does not) and whether it is still needed.

## Legacy code

`legacy/` holds superseded entry points, SLURM scripts and configs. Nothing imports it. Delete a file there
once nobody uses it; git history keeps it.
