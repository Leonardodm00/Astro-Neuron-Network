#!/usr/bin/env bash
# Smoke test of pack_outbox.sh (SPEC Block 35) on a synthetic campaign folder.
#   bash smoke_test_pack_outbox.sh          about 10 s; exit 1 if a check fails
# Everything is written under a folder made with mktemp -d and removed at the end.
# Keep this file pure ASCII with LF line endings.
set -u
export LC_ALL=C
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TOOL="$HERE/pack_outbox.sh"
T="$(mktemp -d)"; trap 'rm -rf "$T"' EXIT
export HOME="$T/home"; mkdir -p "$HOME"
export OUTBOX="$T/outbox"
PASS=0; FAIL=0
ok()   { PASS=$((PASS+1)); echo "PASS  $1"; }
bad()  { FAIL=$((FAIL+1)); echo "FAIL  $1"; [ $# -gt 1 ] && echo "      $2"; }
check(){ if eval "$2"; then ok "$1"; else bad "$1" "$2"; fi; }
run()  { bash "$TOOL" "$@"; }

# ---- a campaign: 5 task folders of different sizes, root files, a _scratch ----
C="$T/work/campaign_demo"; mkdir -p "$C"
mk() { mkdir -p "$(dirname "$1")"; head -c "$2" /dev/urandom > "$1"; }
for k in 0 1 2 3 4; do
    u="$C/sweep_cpu_task000$k"
    for t in 0 1; do
        mk "$u/topo_0000$t/topology.npz" 3000
        for i in 0 1 2; do mk "$u/topo_0000$t/iter_0000$i.npz" $((20000 + 9000 * k)); echo "{\"iter\": $i}" > "$u/topo_0000$t/iter_0000$i.json"; done
    done
    echo '{"n": 1}' > "$u/job_args.json"
done
mkdir -p "$C/sweep_cpu_task0002/_scratch/worker_000"; mk "$C/sweep_cpu_task0002/_scratch/worker_000/main.o" 50000
mkdir -p "$C/sweep_cpu_task0003/empty_dir"
echo "provenance" > "$C/PROVENANCE_x.txt"; mkdir -p "$C/campaign_index"; mk "$C/campaign_index/theta_all.npy" 4000
find "$C" -exec touch -d '2 hours ago' {} +
SNAP_BEFORE="$(cd "$C" && find . -type f -exec sha256sum {} + | sort -k2 | sha256sum)"

# ---- plan ----------------------------------------------------------------------
out="$(run plan "$C" --batch-gb 0.0002 2>&1)"; rc=$?
check "plan exits 0" '[ "$rc" = 0 ]'
P="$OUTBOX/campaign_demo/PLAN.tsv"
check "plan lists 5 units and _root" '[ "$(awk "NR>1" "$P" | wc -l)" = 6 ] && grep -q "	_root	" "$P"'
check "plan has several batches" '[ "$(awk -F"\t" "NR>1 {print \$1}" "$P" | sort -u | wc -l)" -ge 3 ]'
want_bytes=$(cd "$C" && find sweep_cpu_task0002 -name _scratch -prune -o -type f -printf '%s\n' | awk '{s+=$1} END{print s}')
check "a unit's bytes are those of its files, _scratch left out" '[ "$(awk -F"\t" "\$2==\"sweep_cpu_task0002\" {print \$3}" "$P")" = "$want_bytes" ]'
check "a unit's file count" '[ "$(awk -F"\t" "\$2==\"sweep_cpu_task0000\" {print \$4}" "$P")" = 15 ]'
check "no batch above the limit unless it is one unit" 'awk -F"\t" "NR>1 {n[\$1]++; s[\$1]+=\$3} END{for (b in n) if (s[b]>214748 && n[b]>1) exit 1}" "$P"'
run plan "$C" >/dev/null 2>&1; check "a second plan is refused" '[ $? = 2 ]'
NB=$(awk -F"\t" 'NR>1 {print $1}' "$P" | sort -n | tail -1)

# ---- pack ----------------------------------------------------------------------
out="$(run pack "$C" 1 --jobs 2 2>&1)"; rc=$?
check "pack of batch 1 exits 0" '[ "$rc" = 0 ]'
B1="$OUTBOX/campaign_demo/batch_001"
check "batch 1 has SHA256SUMS and BATCH_INFO.txt" '[ -s "$B1/SHA256SUMS" ] && [ -s "$B1/BATCH_INFO.txt" ]'
check "sha256sum -c passes in batch 1" '(cd "$B1" && sha256sum -c SHA256SUMS >/dev/null 2>&1)'
check "status: batch 1 PACKED, batch 2 PLANNED" 'run status "$C" | grep -q "batch 001  PACKED" && run status "$C" | grep -q "batch 002  PLANNED"'
out="$(run pack "$C" all --jobs 3 2>&1)"; rc=$?
check "pack all exits 0" '[ "$rc" = 0 ]'
check "pack all says the first batch's tars are already there" 'echo "$out" | grep -q "^have "'
M="$OUTBOX/campaign_demo/MANIFEST.tsv"
check "manifest: header and 6 rows" '[ "$(wc -l < "$M")" = 7 ] && head -1 "$M" | grep -q "^batch	tar	bytes	sha256	entries	packed_utc$"'
check "manifest hashes equal the tars'" 'awk -F"\t" "NR>1 {printf \"%s  batch_%03d/%s\n\", \$4, \$1, \$2}" "$M" | (cd "$OUTBOX/campaign_demo" && sha256sum -c >/dev/null 2>&1)'
check "manifest sizes equal the tars'" 'awk -F"\t" "NR>1 {printf \"batch_%03d/%s %s\n\", \$1, \$2, \$3}" "$M" | while read -r f b; do [ "$(stat -c %s "$OUTBOX/campaign_demo/$f")" = "$b" ] || exit 1; done'

# ---- the tars rebuild the campaign, without _scratch --------------------------
R="$T/restore/campaign_demo"; mkdir -p "$R"
for f in "$OUTBOX"/campaign_demo/batch_*/*.tar; do tar -xf "$f" -C "$R"; done
check "restored tree equals the source, _scratch apart" 'diff -r -x _scratch "$C" "$R" >/dev/null'
check "an empty folder is restored" '[ -d "$R/sweep_cpu_task0003/empty_dir" ]'
check "no _scratch in any tar" '[ -z "$(find "$R" -name _scratch)" ]'
check "the member lists exist and match" '[ "$(gzip -dc "$OUTBOX/campaign_demo/lists/sweep_cpu_task0001.list.gz" | wc -l)" = "$(cd "$C" && find sweep_cpu_task0001 | wc -l)" ]'
SNAP_AFTER="$(cd "$C" && find . -type f -exec sha256sum {} + | sort -k2 | sha256sum)"
check "the source is unchanged" '[ "$SNAP_BEFORE" = "$SNAP_AFTER" ]'
check "the source holds no new file" '[ -z "$(find "$C" -newer "$P" -type f)" ]'

# ---- resume, damage, release ---------------------------------------------------
before="$(stat -c %Y "$B1"/*.tar | sort | sha256sum)"; sleep 1
run pack "$C" 1 >/dev/null 2>&1
check "packing a packed batch again rewrites nothing" '[ "$before" = "$(stat -c %Y "$B1"/*.tar | sort | sha256sum)" ]'
victim="$(ls "$B1"/*.tar | head -1)"; cp "$victim" "$T/keep.tar"; printf 'X' | dd of="$victim" bs=1 seek=700 conv=notrunc 2>/dev/null
run verify "$C" 1 >/dev/null 2>&1; check "verify finds a damaged tar" '[ $? != 0 ]'
cp "$T/keep.tar" "$victim"
run verify "$C" 1 >/dev/null 2>&1; check "verify passes on the intact batch" '[ $? = 0 ]'
run release "$C" 1 >/dev/null 2>&1; check "release without --yes deletes nothing" '[ $? = 3 ] && ls "$B1"/*.tar >/dev/null 2>&1'
run release "$C" 1 --yes >/dev/null 2>&1; rc=$?
check "release --yes deletes the tars and keeps the checksums" '[ "$rc" = 0 ] && ! ls "$B1"/*.tar >/dev/null 2>&1 && [ -s "$B1/SHA256SUMS" ] && [ -f "$B1/RELEASED" ]'
check "status says RELEASED" 'run status "$C" | grep -q "batch 001  RELEASED"'
run pack "$C" 1 >/dev/null 2>&1; check "a released batch is not packed again" '! ls "$B1"/*.tar >/dev/null 2>&1'
check "the manifest still lists every tar" '[ "$(wc -l < "$M")" = 7 ]'
run release "$C" 1 --yes >/dev/null 2>&1; check "releasing twice is refused" '[ $? = 2 ]'
check "the source is unchanged after release" '[ "$SNAP_BEFORE" = "$(cd "$C" && find . -type f -exec sha256sum {} + | sort -k2 | sha256sum)" ]'

# ---- a campaign still being written -------------------------------------------
C2="$T/work/campaign_live"; cp -a "$C" "$C2"; find "$C2" -exec touch -d '2 hours ago' {} +
touch "$C2/sweep_cpu_task0001/topo_00001/iter_00002.npz"
out="$(run plan "$C2" --batch-gb 1 2>&1)"; rc=$?
check "plan refuses a folder changed in the last 30 min, and names the unit" '[ "$rc" = 2 ] && echo "$out" | grep -q sweep_cpu_task0001'
run plan "$C2" --batch-gb 1 --force >/dev/null 2>&1
out="$(run pack "$C2" all 2>&1)"; rc=$?
check "pack skips the unit that is being written and reports failure" '[ "$rc" != 0 ] && echo "$out" | grep -q "^SKIP   sweep_cpu_task0001"'
check "the batch is not complete: no SHA256SUMS" '[ ! -e "$OUTBOX/campaign_live/batch_001/SHA256SUMS" ]'
find "$C2" -exec touch -d '2 hours ago' {} +
run pack "$C2" all >/dev/null 2>&1; check "once quiet, the same command completes the batch" '[ $? = 0 ] && [ -s "$OUTBOX/campaign_live/batch_001/SHA256SUMS" ]'

# ---- refusals ------------------------------------------------------------------
run pack "$C" 99 >/dev/null 2>&1; check "an unknown batch is refused" '[ $? = 2 ]'
run pack "$C" 2x >/dev/null 2>&1; check "a batch that is not a number is refused" '[ $? = 2 ]'
run verify "$C" 02 >/dev/null 2>&1; check "a batch written 02 is batch 2" '[ $? = 0 ]'
run status "$T/work" >/dev/null 2>&1; check "status without a plan is refused" '[ $? = 2 ]'
OUTBOX="$C/inside" run plan "$C" >/dev/null 2>&1; check "an outbox inside the campaign is refused" '[ $? = 2 ] && [ ! -e "$C/inside/campaign_demo" ]'
rmdir "$C/inside" 2>/dev/null
mkdir -p "$T/only_root"; echo x > "$T/only_root/a.txt"; find "$T/only_root" -exec touch -d '2 hours ago' {} +
run plan "$T/only_root" >/dev/null 2>&1 && run pack "$T/only_root" all >/dev/null 2>&1
check "a folder without units becomes one _root.tar" '[ -f "$OUTBOX/only_root/batch_001/_root.tar" ] && tar -tf "$OUTBOX/only_root/batch_001/_root.tar" | grep -qx a.txt'

# ---- one, logs -----------------------------------------------------------------
L="$T/work/launch"; mkdir -p "$L/campaign_big" "$L/artifacts"; echo code > "$L/HPC_main_sweep.py"; echo ledger > "$L/artifacts/seed_ledger.tsv"; echo huge > "$L/campaign_big/x.npz"
run one launch_demo --exclude 'campaign_*' "$L" >/dev/null 2>&1; rc=$?
E="$OUTBOX/_extras"
check "one: the folder without its campaigns" '[ "$rc" = 0 ] && tar -tzf "$E/launch_demo.tar.gz" | grep -q "launch/artifacts/seed_ledger.tsv" && ! tar -tzf "$E/launch_demo.tar.gz" | grep -q campaign_big'
for n in demo_job.o101.1 demo_job.e101.1 demo_job.o102 other_job.o7 notalog.txt; do echo "$n" > "$HOME/$n"; done
run logs demo_job >/dev/null 2>&1
check "logs: the three logs of that job name, and no other file" '[ "$(tar -tzf "$E/logs_demo_job.tar.gz" | wc -l)" = 3 ] && ! tar -tzf "$E/logs_demo_job.tar.gz" | grep -q "other_job\|notalog"'
check "the extras have their checksums" '(cd "$E" && sha256sum -c SHA256SUMS >/dev/null 2>&1) && [ "$(wc -l < "$E/SHA256SUMS")" = 2 ]'
run one launch_demo "$L" >/dev/null 2>&1; check "one does not overwrite" '[ $? = 2 ]'

# ---- the PBS wrapper, run directly --------------------------------------------
C3="$T/work/campaign_job"; cp -a "$C" "$C3"; find "$C3" -exec touch -d '2 hours ago' {} +
run plan "$C3" --batch-gb 0.0002 >/dev/null 2>&1
out="$(CAMPAIGN="$C3" BATCHES=1:2 PBS_O_WORKDIR="$HERE" PBS_NCPUS=2 bash "$HERE/pack_job.sh" 2>&1)"; rc=$?
check "pack_job.sh packs the batches it is given and prints the status" '[ "$rc" = 0 ] && echo "$out" | grep -q "batch 001  PACKED" && echo "$out" | grep -q "batch 002  PACKED" && echo "$out" | grep -q "batch 003  PLANNED"'
out="$(BATCHES=1 bash "$HERE/pack_job.sh" 2>&1)"; check "pack_job.sh without CAMPAIGN stops with a message" '[ $? != 0 ] && echo "$out" | grep -q CAMPAIGN'
C4="$T/work/campaign_job2"; cp -a "$C" "$C4"; find "$C4" -exec touch -d '20 minutes ago' {} +
run plan "$C4" --batch-gb 1 --quiet-min 5 >/dev/null 2>&1
out="$(CAMPAIGN="$C4" BATCHES=all PBS_O_WORKDIR="$HERE" PBS_NCPUS=2 bash "$HERE/pack_job.sh" 2>&1)"; rc=$?
check "pack_job.sh with the default window skips a folder changed 20 min ago, prints the status and says NOT COMPLETE" '[ "$rc" != 0 ] && echo "$out" | grep -q "^SKIP " && echo "$out" | grep -q "batch 001  PLANNED" && echo "$out" | grep -q "NOT COMPLETE"'
out="$(CAMPAIGN="$C4" BATCHES=all QUIET_MIN=5 PBS_O_WORKDIR="$HERE" PBS_NCPUS=2 bash "$HERE/pack_job.sh" 2>&1)"; rc=$?
check "pack_job.sh with QUIET_MIN=5 packs it" '[ "$rc" = 0 ] && echo "$out" | grep -q "batch 001  PACKED"'

echo
echo "-- $PASS pass, $FAIL fail"
[ "$FAIL" = 0 ]
