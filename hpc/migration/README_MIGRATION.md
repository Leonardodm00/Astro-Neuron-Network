# Moving a campaign from davinci to OneDrive by hand

| Date | Change |
|---|---|
| 2026-12-28 | v1. Written for the end of the davinci contract (decisions D-022, D-067, D-068, D-069). Tool: `pack_outbox.sh`, SPEC Block 35. |
| 2026-12-30 | v2. First real use, campaign n03 (D-070): section 10 records it; sections 2, 6 and 7 corrected from it (`module load proxy`; the pack job takes `QUIET_MIN`; its log appears only at the end; the VDI's drives; no release is needed while davinci has room; how to open PowerShell). Evidence: the author's pastes of 2026-12-30. |

**What this is for.** The university blocks third-party clients on OneDrive, so
the data travels by hand: packed on davinci, downloaded to the Windows VDI with
MobaXterm, uploaded on the OneDrive website, then freed. This file is the
procedure; `pack_outbox.sh` does the packing and the checksums.

**Status of each statement.** `[SANDBOX]` run in the assistant's sandbox on
synthetic folders; `[NOT RUN]` never run on davinci or on the VDI.

## 1. What the tool does

- One plain tar per task folder (`sweep_<queue>_task<NNNN>`); the run files are
  already compressed, so the tar is not. Everything else in the campaign folder
  (provenance files, an index) goes to `_root.tar`. Folders named `_scratch`
  (compiler build folders) are left out.
- Tars are grouped into batches of about `--batch-gb` each. A batch is one
  folder, `batch_NNN/`, which is what you download and upload.
- Each batch folder holds `SHA256SUMS` and `BATCH_INFO.txt` (the count, the
  size, and the line that checks the batch on Windows).
- `MANIFEST.tsv` lists every tar of the campaign with its size and sha256;
  `lists/` holds the members of every tar.
- It never writes into, changes or deletes the campaign folder. `release`
  deletes only the staged tars of one batch in the outbox, and only with `--yes`.
- A folder with a file changed in the last 30 minutes is refused (`plan`) or
  skipped (`pack`): a campaign is packed only once its jobs have ended.

Verified `[SANDBOX]`: `bash smoke_test_pack_outbox.sh`, 48 checks (the tars
rebuild the folder exactly, the source is unchanged, resume, a damaged tar is
found, release, a folder still being written, the PBS wrapper run directly).
The Windows check line was run in PowerShell 7.4.6 on Linux on an intact batch
and on a batch with one damaged and one missing tar. `[NOT RUN]`: on davinci
(its bash and tar versions, its file system's speed), in a PBS job, in Windows
PowerShell 5.1, with MobaXterm, on the OneDrive website.

## 2. Get the tool on davinci

A separate clone, so the campaign's clone is not touched. On the login node
git reaches GitHub only after `module load proxy` `[CLUSTER 2026-12-30]`:

```bash
module load proxy ; cd ~ && git clone --depth 1 -b sci/equation-codes https://github.com/Leonardodm00/Astro-Neuron-Network.git ann_tools && cd ann_tools/hpc/migration && bash smoke_test_pack_outbox.sh | tail -1
```

Expected last line: `-- 50 pass, 0 fail` (48 at the commit used on 2026-12-30).
Anything else: stop and report it. Never `git pull` in `~/ann_tools` while a
pack job is running: bash reads the script as it runs.

## 3. Before packing a campaign

Its jobs must have ended. To stop the jobs of campaign n03 (this ends the runs
in progress; every finished run stays on disk):

```bash
qdel '2133903[]' '2133904[]' '2133905[]' '2133906[]' ; sleep 60 ; qstat -u $USER
```

Expected: no `lcdup_cam*` line left. Then wait 30 minutes, or pass
`--quiet-min 5` to `plan` and `pack`.

## 4. The small things first

They are a few MB to a few GB and cannot be rebuilt: the patched pipeline
copies, the seed ledger, the launch records, the job logs, the environment.

```bash
cd ~/ann_tools/hpc/migration && L=~/ANN/Astro-Neuron-Network/hpc/Phenomenological_finalv1/LindaColloDUP && bash pack_outbox.sh one launch_LindaColloDUP --exclude 'campaign_*' "$L" && bash pack_outbox.sh logs lcdup_campaign && conda env export -n brian_final > ~/ANN/_outbox/_extras/brian_final_env.yml ; ls -la ~/ANN/_outbox/_extras
```

Expected: three files and `SHA256SUMS` in `~/ANN/_outbox/_extras`. Download
that folder and upload it first.

## 5. Plan the batches

```bash
cd ~/ann_tools/hpc/migration && bash pack_outbox.sh plan ~/ANN/Astro-Neuron-Network/hpc/Phenomenological_finalv1/LindaColloDUP/campaign_lcdup15_rho1300_neur_n03 --batch-gb 40
```

Expected: one line per batch (tars, bytes, files) and a TOTAL line. Choose
`--batch-gb` so that one batch fits on the VDI's disk. The same for
`campaign_lcdup15_rho1300_neur_n03_c43`.

## 6. Pack one or two batches ahead

As a job (the tool needs no conda environment):

```bash
cd ~/ann_tools/hpc/migration && qsub -q cpu -l select=1:ncpus=8,walltime=12:00:00 -o ~/pack_outbox.log -v CAMPAIGN=$HOME/ANN/Astro-Neuron-Network/hpc/Phenomenological_finalv1/LindaColloDUP/campaign_lcdup15_rho1300_neur_n03,BATCHES=1:2 pack_job.sh
```

Progress and result:

```bash
cd ~/ann_tools/hpc/migration && bash pack_outbox.sh status ~/ANN/Astro-Neuron-Network/hpc/Phenomenological_finalv1/LindaColloDUP/campaign_lcdup15_rho1300_neur_n03 ; tail -5 ~/pack_outbox.log
```

Expected: `batch 001  PACKED`. The log named with `-o` appears only when the job
has ended `[CLUSTER 2026-12-30]`; until then follow the job with `status`. A
line starting with `FAIL` means a tar could not be made: report it. A line
starting with `SKIP` means a folder changed in the last 30 minutes: the same
command, run again later, packs only what is missing. If `plan` was given
`--quiet-min 5`, give the job the same value: add `,QUIET_MIN=5` to `-v`.
While davinci has room, pack everything at once with `BATCHES=all`.

## 7. One batch, from davinci to OneDrive

1. **Download.** In MobaXterm's file browser open
   `~/ANN/_outbox/<campaign>/` and drag the folder `batch_001` to the VDI, onto
   a drive with room for it. On the VDI used on 2026-12-30 drive `C:` had about
   40 GB free and the network drive `I:` about 150 GB `[USER]`; list the drives
   with `powershell -Command "Get-PSDrive -PSProvider FileSystem"`. If a
   download stalls, cancel it, delete the partial tar and drag the missing tars
   again: a batch need not travel in one piece.
2. **Check.** Open PowerShell (Start menu, type `powershell`; the Command
   Prompt does not know these commands), go to the batch folder with
   `cd "I:\...\batch_001"`, and paste the line that `BATCH_INFO.txt` gives under
   "Check on Windows" (right-click pastes). It prints nothing while it reads
   the tars, then one line per tar. Every line must start with `OK`. A `BAD`
   line: delete that tar and download it again. A `MISS` line: that tar is
   not there yet.
3. **Upload.** On the OneDrive website open (or create) the folder
   `davinci_archive/<campaign>/` and use Upload, Folder, `batch_001`.
4. **Compare.** The OneDrive folder must show the number of items and about the
   size that `BATCH_INFO.txt` states.
5. **Free the VDI.** Delete the local `batch_001` folder.
6. **Free davinci**, only if its space is needed (on 2026-12-30 the file system
   had 240 T free, so nothing was released and the staged tars stayed as a
   second copy until the end). Only after step 4:

```bash
cd ~/ann_tools/hpc/migration && bash pack_outbox.sh release ~/ANN/Astro-Neuron-Network/hpc/Phenomenological_finalv1/LindaColloDUP/campaign_lcdup15_rho1300_neur_n03 1 --yes
```

7. **Pack the next batch** (step 6 with the next numbers) while the current one
   travels.

The first batch gives the real speed of the two legs; with it the time for the
whole campaign can be computed.

## 8. At the end of a campaign

Upload the records too, so that the archive describes itself:

```bash
cd ~/ann_tools/hpc/migration && bash pack_outbox.sh one records_n03 ~/ANN/_outbox/campaign_lcdup15_rho1300_neur_n03/MANIFEST.tsv ~/ANN/_outbox/campaign_lcdup15_rho1300_neur_n03/PLAN.tsv ~/ANN/_outbox/campaign_lcdup15_rho1300_neur_n03/lists
```

Send `MANIFEST.tsv` to the project chat as well: it is committed to the
repository as the record of what lies on OneDrive.

## 9. Limits

- OneDrive cannot be asked for a sha256, so after the upload only the item
  count and the size are compared. The checksum check happens on the VDI, just
  before the upload. To test the round trip, download one tar back from
  OneDrive and run the check line again.
- A batch is only as safe as the last copy of it: do not release a batch on
  davinci before its upload is compared.
- Rebuilding a campaign from its tars: extract every tar of every batch into
  one folder (`tar -xf <tar> -C <folder>`); the task folders reappear side by
  side.

## 10. Run record: campaign n03, 2026-12-30 `[CLUSTER, the author's pastes]`

- Tool at commit 8939da9 in `~/ann_tools`; self-test on davinci: 48 pass, 0 fail.
- The four jobs of n03 stopped with `qdel` at about 12:38; `aggregate_sweep.py
  --write-index` then gave 483,605 runs (main) and 17,898 (add-on `_c43`).
- Plan with `--batch-gb 40 --quiet-min 5`: main campaign 25 batches, 271 tars,
  1,007,544,306,568 bytes, 1,001,585 files; add-on 1 batch, 15 tars,
  38,419,859,617 bytes, 37,498 files.
- Packed with two jobs (`-q cpu`, 8 cores, `BATCHES=all`): the add-on in about
  a minute, the main campaign in under an hour. Both jobs skipped the folders
  changed in the last 30 minutes (the root folder with the new index; in the
  add-on also the task cut by the stop), because the job did not pass the
  plan's `--quiet-min`; a second `pack` completed them. Staged: 939.13 GiB and
  35.81 GiB. All 26 batches `PACKED`.
- VDI: the first download, to the Desktop on `C:`, stalled at 86 % of the
  thirteenth tar after about 33 GB in nine minutes, with 8.72 GB still free
  (so a stalled connection, not a full disk); the batch was downloaded again
  to `I:` and the check line gave 15 `OK` `[USER: "Everyhtin ok"]`.
- Not yet recorded here: the upload times, the comparison on OneDrive, the
  small-things tar (its first attempt was cut at 689 MB).

