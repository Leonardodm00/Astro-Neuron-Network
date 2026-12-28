#!/usr/bin/env bash
#PBS -N pack_outbox
#PBS -j oe
# PBS wrapper of pack_outbox.sh (SPEC Block 35). Submit from this folder:
#   qsub -q cpu -l select=1:ncpus=8,walltime=12:00:00 -o ~/pack_outbox.log \
#        -v CAMPAIGN=/abs/path/to/campaign_x,BATCHES=1:2 pack_job.sh
# BATCHES: batch numbers separated by ':' (or 'all'). No conda environment is
# needed: the tool is bash and GNU tools only.
# Keep this file pure ASCII with LF line endings.
set -euo pipefail
: "${CAMPAIGN:?set CAMPAIGN to the campaign folder}"
: "${BATCHES:?set BATCHES, for example 1:2 or all}"
TOOL_DIR="${TOOL_DIR:-${PBS_O_WORKDIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}}"
[ -f "$TOOL_DIR/pack_outbox.sh" ] || { echo "ERROR: pack_outbox.sh not found in $TOOL_DIR (submit from the tool's folder, or set TOOL_DIR)" >&2; exit 2; }
JOBS="${NCPUS:-${PBS_NCPUS:-4}}"
echo "[pack_job] $(date -u +%Y-%m-%dT%H:%M:%SZ) host $(hostname) campaign $CAMPAIGN batches $BATCHES jobs $JOBS"
# shellcheck disable=SC2086
bash "$TOOL_DIR/pack_outbox.sh" pack "$CAMPAIGN" ${BATCHES//:/ } --jobs "$JOBS"
bash "$TOOL_DIR/pack_outbox.sh" status "$CAMPAIGN"
echo "[pack_job] done $(date -u +%Y-%m-%dT%H:%M:%SZ)"
