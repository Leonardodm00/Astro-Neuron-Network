# Register review -- network_and_whole -- 2026-12-24

## Verdict: HOLDS WITH CORRECTIONS -- no statement of the 16 units is wrong; two are imprecise, one area description is incomplete, and the rendered document and the enforcement of the revision number fall short of what they claim

## Counts

- Units reviewed: 16 (all of `specs/register/units/network_geometry.yaml`).
- OK: 13. IMPRECISE: 2 (NET-SICCAP-01, NET-GJDEG-01). WRONG: 0. NON-COMPLIANT: 1 (NET-XYLIB-01, through its area's description). MISSING UNIT: 0.
- Findings on the register as a whole: G1 to G8, not in the counts above.
- Reach traced: 16 of 16. 15 by calling `build_topology` with call counters (defaults in Full; Neuronal; `conn_rule='weibull'`; `conn_periodic` alone; `topology_mode='distance'`) and reading how `main` of both drivers calls it; NET-XYLIB by reading only (drivers -> `Neuronal_Network` / `Astrocyte_Group` -> `get2D_rnd_coordinates`). All reach values are right.
- Units not judged: none.

Computed checks, all in agreement with the statements (small random layouts):
the Weibull rule rebuilt independently, bounded and periodic, with chunks of 1, 7 and 59 (same edges, same order);
gap-junction pairs against `scipy.spatial.Voronoi.ridge_points`;
nearest astrocyte and cutoff against a full distance matrix;
library positions against a direct use of `random`;
the empty, two-cell, collinear and coincident cases of `voronoi_astro_gj_pairs` and `sic_pairs`.

Checks by script over the four unit files (272 units, 421 places):
form of every code and ending `-01`: right. Areas used = areas described (16). No stem twice. Every `mirrors` entry exists and is on both sides. `kind` and `reach` within the allowed values.
`history`: 271 identical entries as item 7 says; one (REC-AXES) adds the optional `evidence`, which the format allows. All texts are present in the sources at 37fd747.
Every repository document named in `stated_in` exists, and so do the dossier sections and SPEC blocks it cites (where the reference could be parsed). The files named in each area's description are those of its places.
`label`: every name exists in the three sources (see G7).

## Findings

Line numbers are those of commit 7be2688. LIB = `hpc/Phenomenological_finalv1/ASD_fun_BD_cpp.py`, RUN = `hpc/Phenomenological_finalv1/HPC_single_run.py`.

| ID | unit | A/B/C/D/E/F | severity | what the register says | what the code does | evidence | proposed wording or fix |
|---|---|---|---|---|---|---|---|
| N1 | NET-SICCAP-01 | B | IMPRECISE | "ValueError if max_dist < 0 or is NaN", without a condition | The check comes after the early return for an empty population: with Nn = 0 or Na = 0 an invalid `max_dist` returns two empty arrays | LIB 3186 `if Nn == 0 or Na == 0:` before LIB 3189 `if float(max_dist) < 0.0 or np.isnan(max_dist):`. Run: Nn = 0 with -1, and Na = 0 with NaN, both return empty; both populations present with -1 raises | "If Nn > 0 and Na > 0: ValueError if max_dist < 0 or is NaN (with an empty population the function has already returned empty arrays)" |
| N2 | NET-GJDEG-01 | B, C | IMPRECISE | Name: "degenerate point sets give no gap junctions" | Coincident somata are degenerate too, do not make Delaunay raise, and do give gap junctions: the duplicate is left out of the triangulation and the others are coupled. The guard `Na < 2 or Nn + Na < 3` concerns too few points, not degeneracy. The statement itself is right | Run: one neuron at (5,5), astrocytes at (0,0), (0,0), (10,0), (0,10): pairs 0-3 and 0-2, astrocyte 1 has none. LIB has no `coplanar` test in `voronoi_astro_gj_pairs`; `sic_pairs` has one (LIB 3207) | Name: "too few points or a failed triangulation give no gap junctions". Add: "Coincident points do not raise: a duplicate is dropped by the triangulation and gets no junction (contrast NET-SICDEG)" |
| N3 | NET-XYLIB-01 | D | NON-COMPLIANT | Area NET: "distance-dependent connection, gap-junction, SIC and synapse-astrocyte pair rules" | The unit draws cell positions, which this description does not cover | `areas.yaml`, line of NET; LIB 3030 `get2D_rnd_coordinates` | Add "random cell positions," to the description of NET |
| N4 | NET-WBDIST, -WBKERN, -WBAUT, -WBDRAW | B, D | NOTE | `reach: option:conn_rule`; only the names say "Weibull", no statement gives the option value | They run only with `--conn_rule weibull`; the default `flat` is a value of the same option | RUN 755 `elif conn_rule == 'weibull':`; only NET-WBWRAP writes "Read only with conn_rule = weibull" | Add "Only with conn_rule = weibull" to the four statements |
| N5 | NET-GJVOR, -GJCAP, -GJBID, -GJDEG, -STANN, -STCUT | B, D | NOTE | `reach: full`, no condition | They run only with `topology_mode = wallach` (the default). With `distance` only `sic_pairs` of this module is called | Call counters; RUN 900 `if topology_mode == 'wallach':` | Add "topology_mode = wallach (default)". The reach stays `full` |
| N6 | NET-GJVOR-01 | A | NOTE | The last text runs to `aj = gj - Nn` | It takes in `src, tgt = [], []` (LIB 3132), which belongs to NET-GJBID, and a comment on the distance cap, which is NET-GJCAP | LIB 3130-3132 | Accept, or split the text at the next revision |
| N7 | NET-GJVOR, NET-STANN | A | NOTE | The library that does the work is named (Delaunay, cKDTree) but its import is in no text; NET-SICVOR does include its import | The imports are residue, so replacing the library behind the name is reported as RESIDUE, not under the code | `from scipy.spatial import Delaunay` in `voronoi_astro_gj_pairs`; `from scipy.spatial import cKDTree` in `nearest_astro_for_synapse` | Treat the three alike at the next revision |
| N8 | NET-WBDRAW-01, with RNG-TOPO-01 and TOP-WEIB-01 | F | NOTE | WBDRAW: "rng = default_rng(seed)". RNG-TOPO lists for rng_s "the wiring under conn_rule 'flat', then the bouton distances" | No contradiction, but no unit says what follows: under `weibull` two generators have the same seed, so the bouton draws replay the uniforms of the wiring (see C1) | RUN 764-767 `seed=seed_synapse`; LIB 454 | Add to RNG-TOPO: "under 'weibull' the wiring uses a second generator with the same seed_synapse, so the bouton draws start again from the first number of the wiring's stream" |
| N9 | all 16 | E | NOTE | -- | No missing unit. In the five functions only docstrings, comments and the two imports of N7 are outside the texts | Reading of LIB 406-483, 3030-3048, 3064-3151, 3157-3223, 3226-3272 | None |
| G1 | register, tool | G | NON-COMPLIANT | SPEC Block 31, Purpose: "so that a unit cannot change, appear or disappear without its code changing". The author's rule: when the equation changes "the code is changed" | It can. If the equation is changed in the source and in the unit's `text`, with the code left at `-01`, `check` gives one LAYOUT line; after `freeze` it gives REGISTER OK and the digest is unchanged. Only `diff` between two commits would show it (TEXT, by its SPEC) | Run on a copy: `np.exp(-2*((d / d0) ** beta))` in both files, code NET-WBKERN-01 kept: LAYOUT, then `freeze`, then "REGISTER OK: 272 codes in force", digest `3a8dd97c3277` as before | Make `freeze` refuse a place whose N(text) differs from the frozen one under an unchanged code, or make `diff` against the base a required gate. Until then, correct the Purpose sentence |
| G2 | `specs/REGISTER.md`, header | G | WRONG | "Every equation and every implementation of an algorithm in this repository has an identification code" | Coded are the units reached from the main path of three files. The 73 unreached units have none; nor do the analysis tools, launch packages, range check, replay tools and patch scripts, or the older library copies in `hpc/` and `Phenomenological_finalv1/Giulia/` | SPEC item 10 "Not registered: the 73 units"; decision log D-052 "Not yet inventoried: the analysis tools, ..."; all 421 places lie in 3 files | "Every equation and algorithm reached from the main path of ASD_fun_BD_cpp.py, HPC_single_run.py and HPC_main_sweep.py has a code. Not covered yet: ..." |
| G3 | `specs/REGISTER.md`, table of codes | G | IMPRECISE | Gives code, name, kind, reach, places, fingerprint | The equation is nowhere in the document: `statement`, `stated_in`, `mirrors` and `label` are not rendered. A reader cannot learn from it what a code stands for beyond the name. D-052 describes the document as holding "the equation in full notation" | `specs/REGISTER.md` section 1; decision log D-052, Statement, item 3 | Render the `statement` (and `stated_in`, `mirrors`, `label`), for example one entry per code after the table |
| G4 | `specs/REGISTER.md`, terms | G | IMPRECISE | Uses "Fingerprint", "Residue", "Reach", `option:<name>` and "(doubtful)" (17 names) without a definition; refers to "`scientific-coding`, section 12", which is not in the repository | These are defined in SPEC Block 31, which the header does not name. It does not mention the `# codes:` lines, the way from a code to its lines. Each file has two rows with the same value ("whole file" and `<module>`) | Header and section 4 of `specs/REGISTER.md` | Point to SPEC Block 31; define the terms in one line each; mention the `# codes:` lines and the digest; drop the duplicate rows |
| G5 | `# codes:` lines | G | NOTE | A line names the codes whose text starts in the statement below it (as the SPEC defines) | A code whose text started earlier is not named, which can mislead. 333 later statements covered by a text, of 82 codes, lack that code. Most follow directly under the commented line, but three branches or loops carry only other codes | LIB 3133-3134: `for (gi, gj) in edge_set:` names GJBID and GJCAP, not GJVOR, whose filter it is. RUN 899-900: `if topology_mode == 'wallach':` names only TOP-SAGAU (the `distance` rule), while the branch is TOP-SANEA. RUN 490-491: `if density is not None ...` names only TOP-SIZEA, while the next line is TOP-SIZEN | Name every code whose text overlaps the statement, or state the convention in the header of REGISTER.md |
| G6 | `statement` field | G | NOTE | The statement is the equation as a reader sees it | Nothing guards it: a changed statement passes `check` and leaves the digest as it was | Run on a copy: "P[i, j] = 99 * exp" in NET-WBKERN-01: REGISTER OK | Freeze a fingerprint of the statement too, or have the change audit compare it |
| G7 | `label` of PRI-THBOX, RNG-APPLY, REC-SIDE, REC-RUN, REC-NPZ | D, G | NON-COMPLIANT | SPEC: "the name of an existing identification constant" (one name) | `LOG_BASE = 'natural'` states the logarithm and `RUN_SEED_HOLDER = 'Run_seed_holder'` is an object name: neither identifies a scheme. RNG-APPLY and the three REC units hold several names in one string | HPC_main_sweep.py 632; RUN 530; `specs/register/units/drivers.yaml` | Remove `LOG_BASE` and `RUN_SEED_HOLDER` as labels; allow a list in the format |
| G8 | mirrors of the position draws | D, G | NOTE | NET-XYLIB mirrors TOP-NPOS and TOP-APOS; these two do not name each other | They are the same mathematics as each other as well (uniform on [0, c_max)^2, one with rng_n, one with rng_a) | RUN `rng_n.uniform(0.0, c_max, (Nn, 2))` and `rng_a.uniform(0.0, c_max, (Na, 2))` | Add the pair, or say in the SPEC that mirrors are not transitive |

### Is the author's rule met?

"Each equation / implementation of an algorithm has an alphanumerical identification code": met in part.

- Met: in my part, every equation, rule and algorithm on the main path has one code, tied to its exact lines, with a comment line that leads from the source to the code. An edit of the source alone is meant to be reported (SPEC, amendment 4; its mutation tests were not repeated here).
- Not met, by scope: code outside the three files, and unreached code inside them (G2). The decision log records the first as still to be inventoried; the header does not say so.
- Not met, by enforcement: the revision number changes only if the person who edits changes it (G1).
- Not met, by the document: it lists the codes but not the equations (G3).

## Found in the code (not faults of the register)

- C1. Under `--conn_rule weibull` the wiring and the bouton distances use the same random numbers. `weibull_connections` opens `default_rng(seed_synapse)` and `rng_s`, also `default_rng(seed_synapse)`, is still unused when the boutons are drawn. The comment at RUN 757-762 describes this as starting "from a fresh state". Checked: the first bouton draws equal the inverse-CDF transform of the first wiring uniforms. The k-th draw shares its number with the k-th entry of the pair matrix, in general a different pair; the effect on the statistics was not measured. The default `flat` rule is not affected.
- C2. Under `--conn_periodic` only the wiring is on the torus. Boutons are placed on the straight, unwrapped segment (`vec = post_pos - pre_pos`), and gap junctions, SIC pairs and synapse-astrocyte links use unwrapped distances. Two neurons adjacent across the border are wired as neighbours, and their bouton is placed along a segment about as long as the patch.
- C3. `weibull_connections` states "<= 1 since p0 <= 1" but does not check it, and `main` of `HPC_single_run.py` passes `--p0_conn` on unchecked. p0 = 3, d0 = 0 and d0 = -100 (beta = 1) all ran without an error.
- C4. Degenerate layouts are treated in opposite ways: `voronoi_astro_gj_pairs` returns no junctions silently, `sic_pairs` raises. In Full mode the second runs after the first, so a collinear or coincident layout still stops the build.
- C5. Two astrocytes with no neuron get no gap junction (`Nn + Na < 3`), although their two Voronoi cells share a border; for one neuron and one astrocyte `sic_pairs` does return the pair.

## What was not checked, and why

- The statements of the other 256 units: other reviewers' part. I read those on topology, positions and seeds only to judge mirrors and overlaps.
- No Brian2 network was compiled or run: the network units are plain NumPy and SciPy. The overwriting of the library's positions was read in both drivers, not observed in a run.
- G1 and G6 were tried on a temporary copy with one unit. The `diff` command was not run on it; its behaviour is quoted from the SPEC.
- Whether each `stated_in` passage supports its unit was judged for my 16 units only; for the others only that the document, section or block exists.
- The absence of codes for values was not judged, as instructed.
