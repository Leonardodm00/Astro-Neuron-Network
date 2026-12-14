# HANDOFF 2026-12-12 -- ANN reply to SBI: campaign n02 of LindaColloDUP15, the facts needed to pool it with n01

| Date | Change |
|---|---|
| 2026-12-12 | v1. Reply to the SBI commentary chat's request of 2026-12-12 (four facts about n02, for its decision D-268: one simulated bank from n01 and n02), relayed by the user. Built from the n02 launch output the user brought back on 2026-12-05, the repository at main f2e4ca6 and at f216b00, and the code of both campaigns rebuilt and run in the sandbox. The campaign's own files on davinci were not read: section 6 gives the commands that read them. Corrects section 5 of `HANDOFF_2026-12-04_ANN_reply_to_SBI_replay_and_ranges.md` (tauA and Omega_d were widened after it was written, D-016). |
| 2026-12-14 | v2. Section 5: the user stopped n02 on 2026-12-14 (ANN D-020). Counts before the stop, from davinci: 306,530 sidecars, 6,392 topology folders with metadata, 203 task folders of 1303. Evidence: the user's paste of 2026-12-14 12:09. |

Reader: the SBI project (the commentary chat and the LindDUP pipeline chat).

Tags: `[CLUSTER]` davinci output the user brought back (the n02 launch log, 2026-12-05 10:17 local time); `[REPO]` read in the ANN repository; `[RUN]` run here on the repository's code at the stated commit (Python 3.13.18, numpy 2.5.3, Brian2 2.11.0; davinci's environment not checked); `[OWN]` own arithmetic or inference; **NOT KNOWN** where no source here has it.

## 0. In short

- n02 is `campaign_lcdup15_rho1300_neur_n02`, beside n01 in the LindaColloDUP folder; launched 2026-12-05 as 1303 tasks on the intel queue `[CLUSTER]`.
- Six of the 13 boxes changed: Sigma, tauA, U_0_sr, Omega_d, g_nmda, delta_gA; conn_prob did not. U_0_sr's two boxes are not nested `[RUN]`.
- The vectors are 38 long (g_sic appended as column 37, constant, inert); the 13 free columns keep their indices and coordinates `[RUN]`.
- n01's seed defect is fixed in the code n02 ran (SPEC Block 11) `[REPO; RUN]`; the files confirm it per run (`seed_verified`, section 6).
- The neuron and synapse model is unchanged: both code versions build identical groups in neurons-only mode `[RUN]`.
- Whether n02 has finished is **NOT KNOWN** here; section 6, command 2 counts it.

## 1. Identity

| item | value |
|---|---|
| tag | `lcdup15_rho1300_neur_n02` `[CLUSTER]` |
| folder | `/davinci-1/home/ldellamea/ANN/Astro-Neuron-Network/hpc/Phenomenological_finalv1/LindaColloDUP/campaign_lcdup15_rho1300_neur_n02/` `[CLUSTER]`; n01 is `campaign_lcdup15_rho1300_neur_n01/` in the same folder |
| launch | 2026-12-05 09:17:05 UTC, launch id `20261205T091705Z-9e1bb25f`; `PROVENANCE_20261205T091705Z-9e1bb25f.txt` in the campaign folder `[CLUSTER]` |
| jobs | PBS array `2113190[].pbsserver01`, queue intel, 48 cores per task, `-J 0-1302%7` `[CLUSTER; REPO]`; logs `~/lcdup_campaign.o2113190*`, the job name of n01's tasks too `[REPO]` |
| code | the clone's root pipeline at main f2e4ca6 (the `git pull` before the copy fast-forwarded to it), patched by `apply_freeze_patch.py`, `apply_box_patch.py` and `apply_n02_ranges_patch.py` `[CLUSTER]`. n01: f216b00, likely; the PROVENANCE comparison of `HANDOFF_2026-11-17_reply_to_SBI_LindDUP.md` section 3 has no recorded result `[REPO]` |
| decisions | ANN log D-009 and D-016 (the box), D-018 (336 intel cores), D-019 (submitted without smoke tests, dry run or probe; the launcher's own checks ran) `[REPO]` |

## 2. The 13 free axes and conn_prob

Coordinates `[REPO]`: theta_j = ln(v_j / u_j) on log axes (natural log), theta_j = v_j / u_j on the linear axis (Sigma); `params` holds v_j / u_j. In the files `[REPO]`:
- each run: npz `theta` and `params` (also in the iter json);
- each task's `job_args.json`: `_axis_declaration.swept_axes` (natural-unit `low`, `high` and a `log` flag), `_active_indices`, `_active_param_names`;
- each task's `manifest.json`: `param_bounds`, `param_bounds_theta`, `log_params`, `log_transform` ('natural').

| col | axis | unit u_j | scale | n01 box | n02 box | n01 theta box | n02 theta box | |
|---|---|---|---|---|---|---|---|---|
| 0 | Sigma | mV | lin | [3, 15] | [1, 15] | [3, 15] | [1, 15] | changed |
| 1 | gbarA | nS | ln | [0.01, 10] | same | [-4.60517, 2.30259] | same | |
| 4 | tauA | ms | ln | [10, 2000] | [3, 20000] | [2.30259, 7.60090] | [1.09861, 9.90349] | changed |
| 5 | U_0_ar | 1 | ln | [1e-4, 0.05] | same | [-9.21034, -2.99573] | same | |
| 6 | U_max | 1/ms | ln | [0.1, 1] | same | [-2.30259, 0] | same | |
| 7 | U_0_sr | 1 | ln | [0.1, 1] | [0.01, 0.7] | [-2.30259, 0] | [-4.60517, -0.35667] | changed, not nested |
| 8 | Omega_f_sr | 1/s | ln | [0.1, 4.5] | same | [-2.30259, 1.50408] | same | |
| 9 | Omega_f_ar | 1/s | ln | [0.1, 4.5] | same | [-2.30259, 1.50408] | same | |
| 10 | Omega_d | 1/s | ln | [0.1, 4.5] | [0.02, 4.5] | [-2.30259, 1.50408] | [-3.91202, 1.50408] | changed |
| 14 | g_ampa | nS | ln | [0.01, 10] | same | [-4.60517, 2.30259] | same | |
| 15 | g_nmda | nS | ln | [0.01, 10] | [0.01, 30] | [-4.60517, 2.30259] | [-4.60517, 3.40120] | changed |
| 16 | delta_gA | nS | ln | [0.005, 10] | [0.005, 30] | [-5.29832, 2.30259] | [-5.29832, 3.40120] | changed |
| 17 | x0 | 1 | ln | [0.05, 0.5] | same | [-2.99573, -0.69315] | same | |
| - | conn_prob | 1 | lin | U[0.01, 0.4] | same | not a theta column | not a theta column | |

Basis:
- `[RUN]` The boxes, scales and theta boxes were printed by the two patched modules. n01 is f216b00 rebuilt with its freeze and box patches; its seven files match the reference sha256 of the 2026-11-17 handoff. n02 is f2e4ca6 rebuilt with the three patches the launch log shows. n02's `build_axis_declaration` gives the same 14 boxes, Sigma with `log` False.
- `[CLUSTER]` n02's launch log prints the five patched rows, the g boxes and conn_prob U[0.01, 0.4].
- U_0_sr changed with the registry (SPEC Block 8, commit 004ed7b, 2026-11-03), not with the n02 patch `[REPO]`.

conn_prob, both campaigns `[REPO]`: stored per run as the npz key `conn_prob` (float64; also in the iter json and `topology_meta.json`). It is drawn once per topology, uniform in natural units, and shared by all the runs of that topology.

**Prior overlap** `[RUN, exact; checked by Monte Carlo with 10^6 draws]`. n02's box contains n01's on five axes (Sigma, tauA, Omega_d, g_nmda, delta_gA). U_0_sr is not nested: the two boxes overlap on [0.1, 0.7], n01 alone covers (0.7, 1] and n02 alone [0.01, 0.1).
- On the five widened axes, 27.3 % of n02's prior mass lies inside n01's box.
- On all 13 axes, 12.5 % does (Monte Carlo 12.56 +- 0.03 %).
- 84.5 % of n01's prior mass lies inside n02's box (Monte Carlo 84.54 +- 0.04 %); only U_0_sr cuts it (ln 7 / ln 10).

The two banks are draws from two different priors `[OWN]`.

**Fixed axes** `[RUN]`: the same 10 frozen axes at the same values in both. The freeze string is `Cm,I_inj,VA=-48,DeltaA,VR=-58.2,EC50_ampa,EC50_nmda,alpha_syn,O_G,Omega_G`:

| axis | value |
|---|---|
| Cm | 17.25 pF |
| I_inj | 4.0 pA |
| VA | -48 mV |
| DeltaA | 5 mV |
| VR | -58.2 mV |
| EC50_ampa | 8.6 mM |
| EC50_nmda | 3.0 mM |
| alpha_syn | 1 (inert) |
| O_G | 1.5 (inert) |
| Omega_G | 0.00833 (inert) |

Also fixed, outside the sweep group:
- DeltaT 2 mV, VT -51 mV, gL 1.15 nS;
- the astrocyte axes at their nominal values (inert: no astrocytes);
- in n02 only, g_sic 40.6 nS in column 37 (theta ln 40.6 = 3.70377), inert in neurons-only mode.

I_inj 4.0 pA lies outside its registry box [4.5, 7.5] pA in both campaigns: do not test rows against the registry's full box `[RUN]`.

## 3. What else differs from n01, and what does not

| item | n01 | n02 | basis |
|---|---|---|---|
| vector length (`params`, `theta`) | 37 | 38: g_sic appended as column 37; columns 0-36 have the same names in the same order | `[RUN]` |
| seeds | the defect (section 4) | fixed (section 4) | `[REPO; RUN]` |
| queues, simulations per topology | cfd 192 (163 tasks), cpu 48 (652 tasks) | intel 48 (1303 tasks); one queue | `[REPO]` n01 launcher at f216b00; n01's 192 seen in its data (ANN D-005) `[CLUSTER]`; n02 `[CLUSTER]` |
| task folders | `sweep_cfd_task<NNNN>`, `sweep_cpu_task<NNNN>` | `sweep_intel_task0000` to `sweep_intel_task1302` | `[REPO]` worker's OUTPUT_DIR |
| iter files per topology | `iter_00000` to `iter_00191` (cfd) or `iter_00047` (cpu) | `iter_00000` to `iter_00047` | `[REPO]` |
| capacity at 100 % completion | 2,002,944 runs (target 1e6) | 2,001,408 runs (target 1e6) | `[REPO]`; n02 `[CLUSTER]` |
| keys added per run (npz and iter json) | - | `seed_verified` (True), `topo_seed_base`, `seed_build`, `seed_ic_neuron`, `seed_ic_synapse`, `seed_ic_astro`, `rng_scheme` ('v2-2026-11-04') | `[REPO]` commit 6c50aed; `[RUN]` |
| keys added to `topology_meta.json` | - | `seed_build`, `seed_ic_neuron`, `seed_ic_synapse`, `seed_ic_astro`, `rng_scheme` | `[REPO; RUN]` |
| `manifest.json` `manifest_version` | 5 | 6 | `[RUN]` |
| index from `aggregate_sweep.py --write-index` | `theta_all.npy` N x 37 | N x 38: take the 13 named columns from each | `[OWN]` from the vector lengths |
| state | stopped by the user before 2026-11-19 (ANN D-004) | NOT KNOWN (section 5) | `[REPO]` |

The same in both:
- **Model** `[RUN]`: in neurons-only mode the two code versions build identical neuron and synapse groups (built here from both). The equations (28 and 31 lines), threshold, reset, refractoriness, on-pre code and all 76 namespace constants match.
- **Neuron settings** `[RUN; CLUSTER]`: the refractory clamp is on, with the same dV/dt line in both. The SIC (Block 12) and the astrocyte start state (Block 13) act in Full mode only and write no key in neurons-only runs.
- **Run settings**: simulated time 180 s at dt 0.05 ms `[RUN]`. 1300 neurons/mm^2 on a 350 um square, Nn = 159, no astrocytes (MODE Neuronal, group neuron_synapse). Flat wiring, not periodic.
- **Sizing**: 32 topologies per task, one parameter vector per worker per topology (k = 1), walltime 24 h, conda env `brian_final`. The Brian2 version of each campaign is printed in its task logs (command 3); it was not checked here.
- **Layout**: `sweep_<queue>_task<NNNN>/topo_<NNNNN>/iter_<NNNNN>.npz` and `.json`. Each topology folder has `topology.npz`, `topology_meta.json` and `_failures.jsonl`; each task folder has `job_args.json` and `manifest.json`. A topology folder without `topology_meta.json` holds no run `[REPO]`.

The code between the two campaigns `[REPO]` changed in four commits:
- 004ed7b: the U_0_sr box;
- 6c50aed: Block 11, the seeds;
- 916bf61: Block 12, the SIC, Full mode only;
- 46e41ba: Block 13, g_sic as axis 37 and the astrocyte start state, Full mode only.

## 4. Seeds

**n01** `[REPO]` (`LindaColloDUP15_SBI_brief.md` section 5, handoff 2026-11-17 section 3): the per-run seed never reached the compiled binary.
- Every run's in-run draws (membrane noise, asynchronous release) start from the build seed 50.
- V(0) and bias_unit are the same in every network of the campaign.
- `seed_run` is not the seed that ran, and the npz has no `seed_verified` key.

**n02: the defect is fixed** in the code it ran (SPEC Block 11, commit 6c50aed, 2026-11-04) `[REPO; RUN: derive_network_seeds, install_run_seed, check_run_seed and RNG_SCHEME 'v2-2026-11-04' in the f2e4ca6 modules]`:
- **Task.** seed_master = 869964163 + array index, so 869964163 to 869965465. The launch span is [869964163, 870064163), allocated against every campaign folder and seed ledger under `~/ANN` (n01's included) and disjoint from them `[CLUSTER; REPO seed_alloc.py]`.
- **Topology.** The task's master stream draws, in order: conn_prob, topo_seed_base, the 48 theta and the 48 seed_run `[REPO]`. V(0) and bias_unit come from seed_build = derive_network_seeds(50, topo_seed_base). They are shared by the 48 runs of a topology and differ between topologies.
- **Run.** seed_run reseeds the binary's generators just before the run and is read back afterwards. `seed_verified` True is written only after the read-back. A mismatch stops the task with exit 3.
- **Shared by design within one topology** (n01 too): conn_prob, the wiring, the positions, V(0) and the bias pattern. The runs of a topology differ in theta and in their run seed.

## 5. Has it finished?

**NOT KNOWN** here: no progress report has come back since the launch.

**[corrected 2026-12-14]** The user stopped n02 on 2026-12-14 (ANN D-020), so it will not reach its target. Counted on davinci just before the stop `[CLUSTER]`: 306,530 `iter_*.json` sidecars, 6,392 topology folders with `topology_meta.json`, 203 task folders of 1303 planned. The tasks running at the stop leave partial topologies; command 2 gives the final counts.

What the launch planned `[CLUSTER]`:
- 1303 tasks, at most 7 at a time;
- 32 topologies x 48 runs = 1536 runs per task;
- at most 2,001,408 runs, for a target of 1e6.

`[OWN]` The campaign is very likely not finished:
- To have finished by 2026-12-12 17:46 UTC (7.35 days after the launch), each of the 187 rounds of 7 tasks would have had to end in under 57 minutes (arithmetic).
- The launcher's sizing note estimates 14-18 h per task `[REPO]`.

Commands 2 and 3 settle it.

## 6. Commands (davinci, read-only; from the LindaColloDUP folder, brian_final active)

```bash
cd ~/ANN/Astro-Neuron-Network/hpc/Phenomenological_finalv1/LindaColloDUP && conda activate brian_final
```

**1. Code identity.** The PROVENANCE file against the f2e4ca6 rebuild. Expect `same as f2e4ca6` seven times; the reference sha256 values are in section 7.

```bash
python -c "import glob,re; R={'HPC_main_sweep.py':'e7a6aa4094c6eff0','HPC_single_run.py':'a6b93cef23564de4','ASD_fun_BD_cpp.py':'24ce0c3bf535e5a7','synapse_pdist.csv':'2845430bbccc1bcc','launch_LCDUP.sh':'3f178ee0f53dfaa4','submit_LCDUP.sh':'641b264f485b2f32','seed_alloc.py':'fc3d16b58f150ae5'}; P=sorted(glob.glob('campaign_lcdup15_rho1300_neur_n02/PROVENANCE_*.txt')); print(P); H={m.group(2):m.group(1) for m in re.finditer(r'^([0-9a-f]{64})\s+(\S+)\s*$', open(P[0]).read(), re.M)}; [print('%-18s %-16s %s' % (k, H.get(k, '(absent)')[:16], 'same as f2e4ca6' if H.get(k, '').startswith(v) else 'DIFFERS')) for k, v in R.items()]"
```

**2. Completion, layout, boxes and seeds, from the files.** It reads every task's `job_args.json`, lists every topology folder and opens one npz in about 20 tasks.

```bash
python -c "import glob,json,os,numpy as np; C='campaign_lcdup15_rho1300_neur_n02'; S=sorted(glob.glob(C+'/sweep_*')); A={s: json.load(open(s+'/job_args.json')) for s in S if os.path.isfile(s+'/job_args.json')}; K={s: a['_resolved_n_workers']*a['n_params_per_worker'] for s,a in A.items()}; NT={s: a['n_topologies'] for s,a in A.items()}; T={s: sorted(glob.glob(s+'/topo_*')) for s in S}; L={t: os.listdir(t) for s in S for t in T[s]}; J=lambda t: sum(1 for x in L[t] if x.startswith('iter_') and x.endswith('.json')); M=lambda t: 'topology_meta.json' in L[t]; full=lambda t: M(t) and os.path.dirname(t) in K and J(t)>=K[os.path.dirname(t)]; done=[s for s in S if s in NT and sum(full(t) for t in T[s])>=NT[s]]; P=[t for t in L if M(t) and not full(t)]; D={json.dumps(a['_axis_declaration']['swept_axes'],sort_keys=True) for a in A.values()}; print('task folders', len(S), 'of 1303 planned | with job_args.json', len(A), '| complete', len(done), '(n_topologies', sorted(set(NT.values())), ', k', sorted(set(K.values())), ')'); print('topology folders', len(L), '| without topology_meta.json', sum(not M(t) for t in L), '| complete', sum(full(t) for t in L), '| partial', len(P), 'holding', sum(J(t) for t in P), 'sidecars'); print('sidecars: in complete topologies', sum(J(t) for t in L if full(t)), '| all', sum(J(t) for t in L), '| npz without sidecar', sum(len({x[:-4] for x in L[t] if x.startswith('iter_') and x.endswith('.npz')}-{x[:-5] for x in L[t] if x.startswith('iter_') and x.endswith('.json')}) for t in L)); print('distinct axis declarations', len(D), {k:(v['low'],v['high'],v['log']) for k,v in json.loads(sorted(D)[0]).items()} if D else ''); print('active names', {tuple(a['_active_param_names']) for a in A.values()}); Z=[sorted(glob.glob(t+'/iter_*.npz'))[0] for t in [T[s][0] for s in S[::max(1,len(S)//20)] if T[s]] if glob.glob(t+'/iter_*.npz')]; z=[np.load(f) for f in Z]; print('npz sampled', len(z), '| params', {x['params'].shape for x in z}, '| theta', {x['theta'].shape for x in z}, '| seed_verified True', sum(bool(x['seed_verified']) for x in z if 'seed_verified' in x.files), '| rng_scheme', {str(x['rng_scheme']) for x in z if 'rng_scheme' in x.files})"
```

Expected values:
- `n_topologies [32]` and `k [48]`.
- `distinct axis declarations 1`, with the 14 boxes of section 2 (Sigma `(1.0, 15.0, False)`, conn_prob `(0.01, 0.4, False)`).
- One tuple of 13 active names.
- npz `params {(38,)}` and `theta {(38,)}`.
- `seed_verified True` equal to `npz sampled`, and `rng_scheme {'v2-2026-11-04'}`.

What the counts mean:
- `complete` counts tasks whose 32 topologies each have `topology_meta.json` and 48 sidecars.
- `without topology_meta.json` counts the topology folders that hold no run.
- `partial` counts topologies with fewer sidecars than k. Running tasks have one each; drop the others whole, as for n01.

**3. Scheduler and logs.** Array state, tasks that ended after all 32 topologies, tasks stopped on a seed failure (expect 0), and the Brian2 and numpy versions of n01's arrays (1942752 cfd, 1942753 cpu) and n02's.

```bash
qstat -xf '2113190[].pbsserver01' | sed ':a;N;$!ba;s/\n\t//g' | grep -E 'job_state|array_state_count|array_indices_remaining'; echo "n02 logs $(ls ~/lcdup_campaign.o2113190* 2>/dev/null | wc -l) | ended after all 32 topologies $(grep -l 'outer loop exhausted' ~/lcdup_campaign.o2113190* 2>/dev/null | wc -l) | stopped on a seed failure $(grep -l 'SeedNotAppliedError' ~/lcdup_campaign.o2113190* 2>/dev/null | wc -l)"; for j in 1942752 1942753 2113190; do echo "job $j:"; grep -h '^\[env\]' ~/lcdup_campaign.o$j* 2>/dev/null | sort | uniq -c; done
```

`[RUN]` on test data:
- Commands 1 and 2 ran on a fake campaign tree in this layout. It held a complete task, a partial topology, a topology folder without metadata, an npz without a sidecar, a task folder without `job_args.json` and one altered hash. Each defect was counted once, and the altered hash printed `DIFFERS`.
- Command 3 ran on fake logs, with qstat stubbed.

## 7. Scope and reference values

- **Checked here** `[RUN]`:
  - both campaigns' code rebuilt and patched as on davinci;
  - the modules' registries, freeze results, theta boxes and axis declaration;
  - the neuron and synapse groups built from both versions;
  - the record-key functions in neurons-only mode;
  - the prior overlap;
  - the commands of section 6, on test data.
- **Not read**: the campaign's files on davinci (`job_args.json`, npz, PROVENANCE, logs). Section 6 reads them.
- **Not known**:
  - davinci's Brian2 and numpy versions (command 3 prints them);
  - whether the folder's pipeline copy changed after the launch. Each task re-checks the five n02 rows at its start and exits otherwise `[REPO, submit_LCDUP.sh]`, and command 2's `distinct axis declarations 1` confirms the boxes across tasks.

Reference sha256 of the n02 folder's files, as rebuilt from f2e4ca6 with the three patches `[RUN]`. The patches write no timestamp into the files, so the PROVENANCE values must be equal.

| file | sha256 |
|---|---|
| `HPC_main_sweep.py` (patched) | `e7a6aa4094c6eff0f85fefbc66ac3f8b5ce3d3e1f33258ae186e00d7ae467adc` |
| `HPC_single_run.py` | `a6b93cef23564de49d873054b7229e2311855aa3c0f524a7ad1f363de0110873` |
| `ASD_fun_BD_cpp.py` | `24ce0c3bf535e5a7e15a56bf24ec73db062901890ec140a942da699e761e7638` |
| `synapse_pdist.csv` | `2845430bbccc1bcc74da815c78ffcc1f5bf28300c38281a47efd08b8c18efd0e` (as n01) |
| `launch_LCDUP.sh` | `3f178ee0f53dfaa42788c93f992001d197e538605b91c91537d972b97414f20d` |
| `submit_LCDUP.sh` | `641b264f485b2f320d000e491eac4f03153ce9161638f1b1e84c0e18b7a8421b` |
| `seed_alloc.py` | `fc3d16b58f150ae5054b1bd5f1bba1926689be22df0ca2cc62efad1a093cfa46` (as n01) |
