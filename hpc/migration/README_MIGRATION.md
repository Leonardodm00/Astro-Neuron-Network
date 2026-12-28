# Moving a campaign from davinci to OneDrive by hand

| Date | Change |
|---|---|
| 2026-12-28 | v1. Written for the end of the davinci contract (decisions D-022, D-067, D-068, D-069). Tool: `pack_outbox.sh`, SPEC Block 35. |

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

A separate clone, so the campaign's clone is not touched:

```bash
cd ~ && git clone --depth 1 -b sci/equation-codes https://github.com/Leonardodm00/Astro-Neuron-Network.git ann_tools && cd ann_tools/hpc/migration && bash smoke_test_pack_outbox.sh | tail -1
```

Expected last line: `-- 48 pass, 0 fail`. Anything else: stop and report it.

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

Expected: `batch 001  PACKED`, and in the log `batch 001 complete: ...`. A line
starting with `FAIL` or `SKIP` means that batch is not complete: report it.

## 7. One batch, from davinci to OneDrive

1. **Download.** In MobaXterm's file browser open
   `~/ANN/_outbox/<campaign>/` and drag the folder `batch_001` to the VDI.
2. **Check.** In the VDI open PowerShell in the downloaded `batch_001` folder
   and paste the line that `BATCH_INFO.txt` gives under "Check on Windows".
   Every line must start with `OK`. A `BAD` or `MISS` line: download that tar
   again.
3. **Upload.** On the OneDrive website open (or create) the folder
   `davinci_archive/<campaign>/` and use Upload, Folder, `batch_001`.
4. **Compare.** The OneDrive folder must show the number of items and about the
   size that `BATCH_INFO.txt` states.
5. **Free the VDI.** Delete the local `batch_001` folder.
6. **Free davinci.** Only now:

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
