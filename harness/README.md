# Harness

The scripts here run the suite on a particular machine and record the run. They never change the
code, the data or the outputs: the same commit gives the same `outputs/` everywhere, and the
committed manifests in `expected/` record those bytes.

| Script | Where | What it does |
|---|---|---|
| `run_local.sh <label>` (label required) | any machine with Python 3.9 or later | full suite, record in `runs/<label>-<UTC time>/` |
| `cluster_job.sh` | a Grid Engine cluster | submits `run_local.sh cluster` as a one-core batch job |

The full suite takes about two minutes on one core, so one workstation is enough; a second
machine with a different operating system or processor confirms that the outputs do not depend on
the platform. `runs/` is a record of runs, not an input: nothing reads it. When the records of
the release runs are published, they are added to `runs/` in the release.
