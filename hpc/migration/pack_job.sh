#!/usr/bin/env bash
#PBS -N pack_outbox
#PBS -j oe
# PBS wrapper of pack_outbox.sh (SPEC Block 35). Submit from this folder:
#   qsub -q cpu -l select=1:ncpus=8,walltime=12:00:00 -o ~/pack_outbox.log \
#        -v CAMPAIGN=/abs/path/to/campaign_x,BATCHES=1:2 pack_job.sh
# BATCHES: batch numbers separated by ':' (or 'all'). QUIET_MIN (optional,
# default 30): a folder changed in the last QUIET_MIN minutes is skipped; pass
# the value given to plan, e.g. -v CAMPAIGN=...,BATCHES=all,QUIET_MIN=5.
# No conda environment is needed: the tool is bash and GNU tools only.
# The log named with -o appears only when the job has ended; follow a running
# job with "bash pack_outbox.sh status <campaign>".
# Keep this file pure ASCII with LF line endings.
set -euo pipefail
: "${CAMPAIGN:?set CAMPAIGN to the campaign folder}"
: "${BATCHES:?set BATCHES, for example 1:2 or all}"
TOOL_DIR="${TOOL_DIR:-${PBS_O_WORKDIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}}"
[ -f "$TOOL_DIR/pack_outbox.sh" ] || { echo "ERROR: pack_outbox.sh not found in $TOOL_DIR (submit from the tool's folder, or set TOOL_DIR)" >&2; exit 2; }
JOBS="${NCPUS:-${PBS_NCPUS:-4}}"
echo "[pack_job] $(date -u +%Y-%m-%dT%H:%M:%SZ) host $(hostname) campaign $CAMPAIGN batches $BATCHES jobs $JOBS"
# shellcheck disable=SC2086
rc=0
bash "$TOOL_DIR/pack_outbox.sh" pack "$CAMPAIGN" ${BATCHES//:/ } --jobs "$JOBS" --quiet-min "${QUIET_MIN:-30}" || rc=$?
bash "$TOOL_DIR/pack_outbox.sh" status "$CAMPAIGN"
[ "$rc" = 0 ] || { echo "[pack_job] NOT COMPLETE (exit $rc): see the SKIP or FAIL lines above; the same command packs what is missing"; exit "$rc"; }
echo "[pack_job] done $(date -u +%Y-%m-%dT%H:%M:%SZ)"
