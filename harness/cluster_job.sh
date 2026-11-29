#!/bin/bash
# Harness for a batch cluster with a Grid Engine scheduler (qsub). It runs the same full suite as
# run_local.sh on one core; nothing in the code or the data depends on where it runs.
#
# Submit from the repository root:  qsub harness/cluster_job.sh
# Site-specific lines are marked SITE: adjust the queue and the module name to the cluster.
#$ -N semigroup-mass
#$ -pe smp 1
#$ -q long            # SITE: queue name
#$ -cwd
#$ -j y
#$ -o harness-cluster.log
module load python 2>/dev/null || true   # SITE: a Python 3.9 or later module
sh harness/run_local.sh cluster
