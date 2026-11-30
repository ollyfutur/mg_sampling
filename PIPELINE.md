# Reproduction pipeline (draft)

How every result in `paper/` is produced, from public inputs to figures and tables.
Paths are relative to the repository root (`$PROJECT_DIR`). All shell scripts assume
`source env.sh` (sets `PROJECT_DIR`, `GMX`, `GMXLIB=forcefields/`, adds `scripts/` to
`PATH`, activates `.venv`).

Status: ✅ scripted and outputs present · ⚠️ scripted, but the script does not match
what was run, or a manual step is involved · ❓ information missing

## Overview

```mermaid
flowchart TD
  FF[forcefields/*.ff] --> PREP
  PDB[RCSB PDB / EMDB downloads] --> PREP[structures/*: prepare.sh → min → equil]
  PDB --> EM[density/ reference maps]

  PREP -->|diuridine| METAD[metad/op_mMg_tip3p]
  METAD -->|metad/fit_bias.py| BP[(bias_params.wsv)]
  BP -->|copy, for plotting| METAD3[metad/triuridine]
  BP --> KIN[kinetics/op_mMg_tip3p/λ]
  PREP -->|diuridine| KIN
  KIN -->|kinetics/fit_ramp.py| OPT[(opt_scalings_ramp.txt<br/>opt_alpha_ramp.txt)]

  PREP -->|7ez0, 7ez0_noion| REPLEX[replex/sys/ff/replicateK]
  BP --> REPLEX
  OPT --> REPLEX
  PLUG[ligandexchange + replex_biasvalue plugins] --> REPLEX
  PLUG --> KIN
  PREP -->|7ez0, 7ez0_noion, 7ez0_nomg| PLAIN[plain_md/sys/ff/replicate0]
  PREP -->|1naj| BMD[biased_md/1naj]
  BP --> BMD
  OPT --> BMD

  REPLEX --> ANA[trajectory analysis:<br/>cv.COLVAR, dist, motifs, RDF]
  PLAIN --> ANA
  PREP --> ANA
  REPLEX --> DENS[density maps]
  PLAIN --> DENS
  EM --> DENS

  METAD --> NB01[01-MetadBiasFit]
  METAD3 --> NB01
  KIN --> NB02[02-Kinetics]
  ANA --> NB04R[04-Replex]
  ANA --> NB03[03-IntronBinding]
  DENS --> NB05[05-DensityMaps]
  NB05 --> NB06[06-IndividualMotifAssessment]
  ANA --> NB06
  BMD --> NB0X[0X-DNABiasedMD]
```

Out of scope for now: CASP17 (`casp17/`, `07-CASP17`). Deferred: density maps (to be redone).

## 0. Software and external dependencies

| Item | Where | Status |
|---|---|---|
| GROMACS 2023.5 patched with PLUMED 2.10 (`gromacs/2023/2023.5-plumed-2.10b`, `plumed/2.10/2.10bnl-patch` on Leonardo) | cluster modules | ✅ |
| PLUMED plugins `LigandExchange.so`, `ReplexBiasValue.so` | external repos `ligandexchange/`, `replex_biasvalue/` (`make`), see README | ✅ (commit/version to pin ❓) |
| pdbfixer | `pyproject.toml` (git pin) | ✅ |
| Python package `mg_sampling` | `src/`, `pyproject.toml` | ✅ |
| cryomap (density maps) | `pyproject.toml`, pinned at commit `3aed484` (rigid and local alignment in `ForwardDensity`, fast neighbour search, `trim` and frame-wise filters on ensembles) of the private repo `github.com/ollyfutur/cryomap` (installed over SSH) | ✅ |

## 1. Force fields

| Output | Produced by | Status |
|---|---|---|
| `forcefields/amber14sb_{mMg,nMg}_tip3p.ff` | modified by hand; treated as raw input. `forcefields/originals/` is kept for reference only | ✅ |

## 2. Reference data (downloads)

| Output | Produced by | Status |
|---|---|---|
| `structures/{9CBU,9CBW,9CBX,9CBY,7EZ0}_fixed.pdb` | `structures/get_ref_files.sh` (RCSB + pdbfixer) | ✅ |
| `structures/9cbu/9CBU_fixed.pdb` | copy of the above? | ⚠️ |
| `structures/*/ff/7ez0_fixed.pdb` | pdbfixer line in each `prepare.sh` (`--keep-heterogens=all` for 7ez0, `none` for 7ez0_noion and 7ez0_nomg) | ✅ |
| `density/emd_42499.mrc` (+ 42498, 31385, half maps 1/2) | `density/get_ref_files.sh` (EMDB) | ✅ |
| `density/emd_42499_Con2-2.2A_half_{A,B}.mrc` (used by 05, 06) | `density/get_ref_files.sh`, from https://github.com/DasLab/Water-CryoEM-ribozyme/tree/main/maps (commit `d470420`), with the header set to volume; byte-identical to the files used | ✅ |
| `structures/diuridine/diuridine.pdb`, `structures/triuridine/triuridine.gro` | taken from another in-group project; raw input | ✅ |

## 3. System preparation (`structures/<system>/<ff>/`)

For each system, run in its folder:

1. `prepare.sh` → `topol.top`, `repNN/ions2.gro` (pdb2gmx, box, solvation, ions). Ion
   recipe: neutralize with Mg²⁺/Na⁺ 3:1, plus 10 mM MgCl₂ + 50 mM NaCl (7ez0_nomg: Na⁺ only,
   50 mM NaCl).
2. `../../min_posre.slurm` → `repNN/min.gro`
3. `../../equil_posre.slurm` → `repNN/equil.{tpr,gro}`
4. `../../process_topol.sh` → `processed.top`
5. `../../ion_motif_analysis.sh` → `repNN/MG_motifs.parquet` (before minimization),
   `repNN/MG_motifs_equil.parquet` (after equilibration)

| System / ff | Replicas (`prepare.sh` range) | Used by | Status |
|---|---|---|---|
| `7ez0/mMg_tip3p` | 00–15 | replex (00–15), plain_md (00–07) | ✅ |
| `7ez0/nMg_tip3p` | 00–07 | plain_md (+ `_soft`) | ✅ |
| `7ez0_noion/mMg_tip3p` | 00–15 | replex (00–15), plain_md (00–07) | ✅ |
| `7ez0_noion/nMg_tip3p` | 00–07 | plain_md | ✅ |
| `7ez0_nomg/mMg_tip3p` | 00–07 | plain_md | ✅ (no Mg²⁺, hence no `MG_motifs.parquet`) |
| `1naj/mMg_tip3p` | 00–02 | biased_md | ✅ |
| `diuridine/mMg_tip3p` | single box | metad, kinetics | ✅ own `prepare.sh` (min + equil included, local `min.mdp`/`equil.mdp`) |
| `triuridine/mMg_tip3p` | single box | metad, kinetics | ✅ same |
| `9cbu` | PDB only | motif reference | ✅ `structures/9cbu/ion_motif_analysis.sh` → `MG_motifs.parquet` |

## 4. Bias parameterization

### 4a. Metadynamics on diuridine (and triuridine)
`metad/prepare.sh` → `op_mMg_tip3p/plumed.dat`; `metad/run.slurm` → `COLVAR`, `HILLS`;
`metad/sum_hills.sh` → `fes.dat`; `metad/prepare_static.sh` + `run_static.slurm` →
`static.COLVAR`. Triuridine: same steps with `metad/triuridine/*`. ✅

### 4b. Bias fit → `metad/op_mMg_tip3p/bias_params.wsv` (E, sX, sY)
`metad/fit_bias.py op_mMg_tip3p` (reads `static.COLVAR`, `fes.dat`; never overwrites). ✅
The existing file was produced by `notebooks/02-BiasFitting.ipynb` (L-BFGS-B; at tag
`pre-notebooks-removal`) and is kept as the reference. L-BFGS-B is unreliable on this non-smooth loss (it reaches a different minimum
for each scipy version, never the reference), so the script uses Nelder-Mead, which gives the
same result with scipy 1.13–1.17:

| | E | sX | sY | loss |
|---|---|---|---|---|
| `bias_params.wsv` (reference) | 38.307903 | 0.10098 | 0.287523 | 4.660 |
| `fit_bias.py` (Nelder-Mead) | 38.471147 | 0.102034 | 0.292172 | 4.640 |

`metad/triuridine/op_mMg_tip3p/bias_params.wsv` is a copy of the diuridine fit (no
separate fit), made by `metad/triuridine/prepare.sh`, so that script runs after the fit. ✅

### 4c. Kinetics at constant scaling (diuridine)
`kinetics/prepare.sh` (needs `bias_params.wsv`) → `op_mMg_tip3p/{0.6…1.2}/plumed.dat`;
`kinetics/run.slurm` (in each scaling folder) → `COLVAR`. ✅
**Special case, made by hand (no prepare script): the unbiased reference runs
`op_{mMg,nMg}_tip3p/0.0`.** They are kept: being unbiased, the bias bug of the archived runs
doesn't affect them. Their tracked inputs are the record of how they were made:
`plumed.dat` (run) and `plumed_analysis.dat` (post-processing → `cv.COLVAR`, read by
`02-Kinetics`) in each `0.0/` folder. The run used the same `grompp` + `mdrun -plumed
plumed.dat` as `kinetics/run.slurm`, with `nsteps` changed by hand; the post-processing is
`plumed driver --plumed plumed_analysis.dat --ixtc run.xtc --trajectory-stride 0 --timestep 0.002`
(`op_mMg_tip3p/0.0/analysis.slurm`). The two runs use different restraints:

| Run | Set up | Restraint (`plumed.dat`) | Length | PLUMED |
|---|---|---|---|---|
| `op_mMg_tip3p/0.0` | May 2026, by hand from the 0.6 `plumed.dat` with `bias:` commented out | `UPPER_WALLS` at 0.8 nm on Mg – **COM(O1P, O2P)** distance | 5·10⁹ steps = 10 µs (`nsteps` edited by hand; `run.mdp` says 400 ns) | 2.9.2 |
| `op_nMg_tip3p/0.0` (and `op_mMg_opc/0.0`, not used) | May 2025, by hand; index group `O_Phosphate_1` as in `archive/prepare.sh` | `UPPER_WALLS` at 0.8 nm on Mg – **single O1P** distance | 5·10⁸ steps = 1 µs | 2.10b |

The biased runs (0.6–1.2) use the same restraint as `op_mMg_tip3p/0.0` (wall on Mg –
COM(O1P, O2P), from `kinetics/prepare.sh`), so `op_nMg_tip3p/0.0` is the odd one out.
`02-Kinetics` compares these two runs, which use different restraint definitions. Also,
`op_nMg_tip3p/0.0/plumed.slurm` regenerated `../index.ndx` in Feb 2026 with the new groups,
so the index used for that run is gone.
Decision: keep both runs as they are; the difference in restraint (wall on a single O1P vs
on the COM of O1P/O2P, both at 0.8 nm) is not expected to affect the results.Triuridine at scaling 1.0: `kinetics/triuridine/prepare.sh` + `run.sh` (reuses the
diuridine `bias_params.wsv`). ✅

### 4d. Scaling optimization → `kinetics/op_mMg_tip3p/opt_{scalings,alpha}_ramp.txt`
`kinetics/fit_ramp.py op_mMg_tip3p` (from the 4c `COLVAR` files; never overwrites). ✅
Three steps: WHAM over the 7 runs; α(λ) such that ΔG_bind doesn't depend on λ
(deterministic); ladder λ_k (12 replicas, λ 0 → 1) with uniform exchange acceptance, after
resampling M = 150 independent systems (stochastic, `--seed`).
The existing files were produced by `notebooks/04-FittingRamp.ipynb` (unseeded; at tag
`pre-notebooks-removal`) and are kept as the reference. Checks:
- α: the refit at the saved λ_k matches `opt_alpha_ramp.txt` within 5·10⁻⁶ kJ/mol.
- λ_k: refits with seeds 0–2 differ from the saved ladder by ≤ 0.013; on their resampled
  data, the saved ladder gives acceptances 0.58–0.62 (refits: uniform 0.595–0.600).

Replex uses the first 8 values (λ up to 0.866): the benefit saturates above λ ≈ 0.8.
`kinetics/prepare_ramp.sh` (validation runs `op_mMg_tip3p_ramp`) hard-codes the alphas;
those runs are no longer on disk and the paper doesn't read them.

## 5. Production simulations

### 5a. Replica exchange (`replex/<sys>/mMg_tip3p/replicate{0,1}/`)
Systems `7ez0`, `7ez0_noion`; replicate 0 uses equilibrated replicas 00–07, replicate 1
uses 08–15.
1. `replex/prepare.sh` (all systems and replicates in one call) → `index.ndx`, `ref_subset.pdb`, `bias_params.wsv`, `opt_*_ramp.txt`, `plumed.dat` (via
   `generate_plumed.sh`), `processed.top`, `repNN/input.gro`.
2. `replex/run.slurm` → `repNN/run.{tpr,xtc}`, `bias.COLVAR.<i>`, `rmsd.COLVAR.<i>`,
   `bias_index.xvg` (PLUMED outputs; `<i>` = replica index 0–7). Final length 300 ns
   (`-until 300000`). ✅

### 5b. Plain MD (`plain_md/<sys>/<ff>/replicate0/repNN`, 8 replicas each)
`7ez0/{mMg,nMg,nMg_soft}`, `7ez0_noion/{mMg,nMg}`, `7ez0_nomg/mMg`.
1. `plain_md/prepare.sh` (all systems in one call; soft: `prepare_soft_restr.sh` +
   `generate_plumed_soft.sh`) → `replicate0/{plumed.dat` (RMSD restraint), `processed.top`,
   `repNN/input.gro}`.
2. `sbatch $PROJECT_DIR/plain_md/run_single_light.slurm` in each `repNN/` (600 ns), except
   `7ez0_nomg`: `sbatch $PROJECT_DIR/plain_md/run_single_light.slurm 400000` (400 ns, which
   is why the notebooks read it up to frame 4000).
For the three `7ez0` systems (`mMg`, `nMg`, `nMg_soft`), `rep00–03` started from an earlier
preparation with the same recipe, composition, equilibration and residue numbering:
`structures/7ez0/archive/<ff>/rep00–03/equil.gro` (on disk, not tracked). `rep04–07` and all
other systems started from the current `structures/` replicas. A rerun from the current
replicas is statistically equivalent.

### 5c. Biased MD on DNA (`biased_md/1naj/mMg_tip3p`)
`biased_md/prepare.sh` (λ index 7, uses `bias_params.wsv` + `opt_*_ramp.txt`) +
`run_single_light.slurm`. ✅

### 5d. CASP17 (`casp17/W2385`, `W2386`)
Out of scope for now (inclusion in the paper undecided). No preparation or run scripts tracked.

## 6. Trajectory analysis

| Output | Produced by | Read by | Status |
|---|---|---|---|
| `replex/.../repNN/cv.COLVAR.<i>` | `replex/analysis.slurm` (`generate_plumed_analysis.sh` + `plumed driver`) | 04-Replex | ✅ `<i>` = replica index 0–7 within the replicate, as for `bias.COLVAR.<i>` (replicate 1 files renamed from 8–15 on 2026-11-13) |
| `replex/.../repNN/dist_{MG_O_Phosphate,O_Phosphate_MG}.xvg` | `replex/compute_ion_dist.slurm` | 04-Replex | ✅ |
| `{replex,plain_md}/.../repNN/{MG,NA}_motifs.parquet` | `replex/ion_motif_analysis.{sh,slurm}`, `plain_md/ion_motif_analysis.sh` (CLI `ion_motif_analysis`) | 03 (`pipeline.data.load_motifs`), 06 (`pipeline.data.load_occupancy`) | 🔁 to be rerun during the analysis refactor; keep one variant (the two replex scripts differ: `--outer_cutoff 5.0 --standardize` vs `--outer_cutoff 0`) |
| `replex/7ez0/mMg_tip3p/replicate0/remuxed/0_trajout.xtc` | `replex/remux.sh` (`trjcat -demux`), run in `replicate0/` | — | ✅ |
| `.../remuxed/0_{MG,NA,CL}_RNA_rdf.xvg` | `replex/compute_rdf.sh`, run in `remuxed/` | 03 | ✅ |
| `plain_md/7ez0/nMg_tip3p/replicate0/rep00/{MG,NA,CL}_RNA_rdf.xvg` | `plain_md/compute_rdf.sh` | 03 | ✅ |
| `{replex,plain_md}/.../repNN/ion_counts.parquet` (total and bulk water/ion counts for bulk cutoffs 30–50 Å, every 1 ns, all λ) | `analysis/submit_ion_counts.sh` → `ion_counts.slurm <system>` (array index = replicate) → `ion_counts.py <system> <k> [--radii …]` | 03 (`pipeline.data.load_ion_counts`; cutoff `BULK_RADIUS` = 40 Å, convergence figure) | ⏸ to be run (≈ 15 min per plain MD replica, ≈ 1 h per replex replicate) |
| `density/global/<sys>_<ff>_<k>` (one cryomap `GridEnsemble` per replicate, rigid fit of the RNA) | `density/submit_density.sh` → `density_maps.slurm <system>` (array index = replicate) → `density_maps.py <system> <k>` | `density/block_maps.py` (→ 05), `density/motif_maps.py` (→ 06) | ✅ plain MD (computed with `fit_rot_trans`; the current `ForwardDensity(align=…)` path gives the same maps within 1e-4); ✅ replex recomputed 2026-11-27 with the fixed `ParallelReader.demux` (below) |
| `density/local/align<A>_out<O>/<sys>_<ff>_<k>` (local fit: each residue fitted on the RNA atoms within A Å, carrying the atoms within O Å, copies weighted 1/N) | `density/submit_density.sh --align-radius A --out-radius O` (same scripts) | `density/block_maps.py` (→ 05), `density/motif_maps.py` (→ 06) | ✅ 10/10 (replex recomputed 2026-11-27 as above; replaces `density/archive/forward_density_local.py`); ≈ 1.8 s/frame on one core here (0.8 s local fits + 1.0 s density on the local GPU) |
| `density/blocks/{global,local/align10_out10}/<sys>_<ff>` (mean map of each continuous trajectory: plain MD replica, or replex replica within a replicate; weighted by its number of frames) | `density/block_maps.py` (reads each family once, ≈ 2 min per system) | 05, 06 (`pipeline.density.load_blocks`) | ✅ 16 outputs, 485 MB (replex recomputed 2026-11-27) |
| `density/motifs/{global,local/align10_out10}/<sys>_<ff>` (per motif: mean map of the frames where it is occupied, per continuous trajectory, on the voxels within 6 + 5 Å of its atoms in 9CBU; `motifs.parquet`) | `density/motif_maps.py` (reads each family once, ≈ 4 min per plain MD system) | 06 (`pipeline.density.load_motif_maps`) | ✅ all 7 systems with Mg²⁺, both families (2026-11-27; replex ≈ 8 min per system and family). Motifs with a hydrogen among their inner-sphere ligands (the motif analysis counts any `nucleic` atom within 2.8 Å) are skipped: absent from 9CBU, and never above p = 0.03 |

## 7. Paper notebooks (run order)

| Order | Notebook | Reads | Writes |
|---|---|---|---|
| 1 | `01-MetadBiasFit` | metad COLVAR/static.COLVAR/bias_params (di- and triuridine) | `figures/metad_fes`, `bias_barrier`, triuridine variants |
| 2 | `02-Kinetics` | kinetics COLVARs (0.0–1.2, triuridine), `bias_params.wsv` | kinetics figures |
| 3 | `04-Replex` | replex `bias.COLVAR`, `cv.COLVAR`, `bias_index.xvg`, `dist_*` | `figures/replex/*_{system}_{ff}_replicate{rep}.pdf` (all systems and replicates in one run) |
| 4 | `03-IntronBinding` | `{MG,NA}_motifs.parquet`, `bias.COLVAR.<i>`, `ion_counts.parquet`, structure motif files (7ez0, 9cbu), RDFs | ion-binding figures (time series, site types, bound/outer/bulk, denticity, bulk concentration, ion excess, per-residue occupancy, RDFs) |
| 5 | `05-DensityMaps` | block maps, EM maps (half maps resampled in the bootstrap), `9CBU_fixed.pdb` | map sections, B-factor scans, correlation figures (no data files) |
| 6 | `06-IndividualMotifAssessment` | motif parquets (summarized on the fly) and structure motif files, block and motif maps, half maps, replex trajectories (highlighted motifs only) | `figures/`: `motif_{table,count,recovery}.tex`, `motif_highlight/*`, figures |
| — | `07-CASP17` | casp17 trajectories | out of scope for now |
| — | `0X-DNABiasedMD` | biased_md trajectories | per-rep parquet cache |

`0X-DNABiasedMD` imports `summarize_motifs` and `compress_motifs` from `mg_sampling.motifs`,
which were never committed: it fails at that cell. ❓
Retired on 2026-11-16 (in git history): `Figures copy 3`, `IndividualSiteAssessment`,
`IonCompetitionModel`, `RNADynamics`.

## Open questions

None at the moment.

Resolved: the `7ez0_nomg` plain MD runs are 400 ns long (the other plain MD runs are 600 ns); the unbiased `kinetics/*/0.0` runs are kept as they are, despite their different
restraints; all final plain MD systems used `run_single_light.slurm`; force fields are hand-modified raw inputs; `diuridine.pdb` and `triuridine.gro`
are raw inputs from another in-group project; the triuridine `bias_params.wsv` is a copy
of the diuridine fit; the Con2-2.2A half maps come from the DasLab Water-CryoEM-ribozyme
repository; replex runs are 300 ns; motif files will be regenerated during the analysis
refactor; density will be redone; CASP17 is out of scope for now.

## Removing `notebooks/` (done)

Rule: a script produces anything a later stage reads; notebooks (`paper/`) only read and plot.
No figure from `notebooks/` is kept. Only two notebooks produced pipeline inputs:

1. ✅ Bias fit (`02-BiasFitting`) → `metad/fit_bias.py`. Done alongside it: `tools.read_plumed_fes`
   no longer drops duplicate times (`fes.dat` has no `time` column).
2. ✅ Ramp fit (`04-FittingRamp`) → `kinetics/fit_ramp.py`.
3. ✅ Package cleanup: `bias.py` keeps `bias_fn` and the fit constants; `classes.py` keeps
   `Sim`, `MetadSim`; removed `optimize_scalings.py` (and its entry point), `stringbase.py`, `plot.py`.
4. ✅ Removed `notebooks/`. The tracked files are at tag `pre-notebooks-removal` (`91ebd24`).
   The ignored files (`archive/`, maps, CSVs) were deleted too; the only data without a
   copy elsewhere was an unused unsharpened EMD-42499 map (2025-11-20) and the old
   `archive/` notebooks and figures.

Also removed the `read_exchanges` and `compare_density` entry points (their modules no longer
exist) and reinstalled the package. The remaining command is `ion_motif_analysis`
(`forward_density` and `align` went with `mg_sampling.density`, 2026-11-27).

## Revising the paper notebooks (in progress)

One notebook at a time, in the order of section 7. Conventions:
- Old outputs of `paper/` (figures, CSV/parquet/pickle caches, maps, `.tex` tables, `graphics/`
  renders) were moved to `paper/archive/` (ignored) on 2026-11-13; every output is regenerated.
- Plot style in `paper/paper.mplstyle` (`plt.style.use("paper.mplstyle")`, identical to the
  former seaborn whitegrid + rcParams); shared labels and colors in `paper/labels.py`,
  imported explicitly. `common.py` (wildcard import) is deleted once no notebook uses it.
- Each notebook starts with its prerequisites (pipeline steps and files) and outputs, imports
  what it uses, and writes figures to `paper/figures/`.

Status: `01-MetadBiasFit` revised; `02-Kinetics` revised (figures and printed rates identical
to the previous version); `04-Replex` revised (loops over the 4 system/replicate pairs; fixed:
`n_{inner,outer,tot}_dist` counted the replica-index column of the distance arrays as a
distance, adding one bound Mg²⁺ whenever replica 0 occupied the state). `04-MotifAnalysis`
removed (2026-11-17): its summaries are computed on the fly by 03 and 06 with
`pipeline.data.load_occupancy` + `motifs.summarize_motifs`; its figure duplicated 06. Fixed on the way: it
compared `time` in ps with `simstart` in ns, so equilibration was not discarded. The
production windows now live in `pipeline.systems` only (replex from 75 ns, as for the
density maps; plain MD from 150 ns, `7ez0_nomg` from 100 ns). The new bootstrap weights each
replica block by Dirichlet(1) × its frame count, i.e. it resamples whole blocks; the old one
used concentrations ∝ frame count, which narrowed the replex intervals (median width at λ0:
0.21 now vs 0.16 before; point estimates identical).
`03-IntronBinding` revised (2026-11-17):
- loads the motif tables once, with `pipeline.data.load_motifs`, for all systems of `SYSTEMS`;
- every average uses the production window and λ0;
- every interval is a bayesian block bootstrap over continuous trajectories (`block_bootstrap`);
- the ion counting moved to `analysis/ion_counts.py`, whose counts are identical to the old CSV cache.

Fixed on the way:
- unbound/outer/inner means skipped frames with no ion of a given type (NaN instead of 0);
- site-type fractions weighted blocks by frame count twice;
- the per-residue figure failed for `7ez0_nomg` (no Mg²⁺);
- display-only cells were dropped, `tight_layout` calls removed (constrained layout as elsewhere).

`05-DensityMaps` revised (2026-11-26):
- it reads the block means (`density/block_maps.py`) of the cryomap maps, for both families (global, local 10/10);
- masks, references, blurring, the B-factor scan and the bootstrapped correlation are in `pipeline.density`, shared with 06;
- the correlation bootstrap is exact at block level (projections and Gram matrix of the centred blocks), 20× faster than averaging maps per resample;
- it writes no data files and no exports;
- about 2½ minutes.

Fixed on the way: the p-values blurred both simulations of a pair with the B-factor of a leftover `sim` from a previous loop. Each simulation now uses its own best B, as for its CC.

Revised again (2026-11-27/30): the bootstrap also resamples the two half maps (Dirichlet(1, 1) weights u, 1 − u; the same draws for all simulations, so the p-values stay paired), and every correlation with the half-map average is corrected for the reference noise (Spearman). With A = S + n_A, B = S + n_B (independent noise of equal variance) and ρ = CC(A, B) within the mask, the mixture uA + (1 − u)B has reliability rel(u) = ρ / (ρ + k(1 − ρ)), k = u² + (1 − u)² (2ρ / (1 + ρ) at u = ½), and CC / √rel(u) estimates the correlation with the noise-free map S. Without the correction the half-map draws only lowered the CC (any u ≠ ½ is a noisier reference): the estimate sat at the top of its interval, and the 1.6–2.5× wider intervals first reported here were that bias, not reference uncertainty. With it, the half-map draws are centred (the CC with A alone, B alone and their mean agree within 0.0015) and widen the intervals negligibly. Corrected values are ×1.016 (RNA + Shell, ρ = 0.94) and ×1.10 (core phosphate shell, ρ = 0.70) the raw ones; rankings and p-values within a mask are unchanged. The half maps are read on the grid of `emd_42499.mrc` (their headers give 0.8199986 Å voxels instead of 0.82 Å, < 4·10⁻⁴ Å over the box).

`06-IndividualMotifAssessment` revised (2026-11-27):
- motif maps from the shared per-frame maps (`density/motif_maps.py`) instead of recomputing them from the trajectories in the notebook; "local" is now the per-residue fit of 05 (it was a fit of the RNA atoms within 10 Å of each motif);
- motif summaries on the fly (`load_occupancy` + `summarize_motifs`), structure motifs from `structures/*/MG_motifs*.parquet`; best B-factors recomputed (core phosphate shell, as before);
- p_cryo: exact bootstrap over the blocks and the two half maps (`pipeline.density.mixture_cc_bootstrap`), 101 fractions instead of 21; correlations (and CC_max) corrected for the reference noise as in 05, with ρ within each motif region (median 0.91, 5% below 0.55: factor median 1.025, max 1.52); best f is unaffected by the correction; the blur is applied in the box around each motif (cryomap `trim`), unstored voxels counting as zero;
- outputs in `figures/`; dead and duplicated cells removed, display-only scatter plots saved as figures.

Fixed on the way: `motif_table.tex` had one `X` column too many, and the gray "low CC" highlight missed the μMg-MD + Cryo column.

## Python packages (reorganized 2026-11-16/17)

Both are installed by `pyproject.toml` (`uv pip install -e .`): `src/mg_sampling` is the
reusable library (nothing specific to these simulations); `pipeline/` holds what is specific
to this project: repository path, simulation temperature, the bias functional form and the
data layout.

| `pipeline` module | Content | Used by |
|---|---|---|
| `__init__` | `PROJECT_DIR` (repository root) | scripts, notebooks |
| `constants` | `RT` at 300 K, `π`, `SWITCH_COEFF` | fit scripts, 01, 02, 04-Replex |
| `bias` | `bias_fn` (barrier-flattening bias) and its fit constants | `metad/fit_bias.py`, 01 |
| `systems` | `SYSTEMS`: production window (start, end in ns) and replicates of each simulated system; `replica_dirs`, `replicas`, `in_window`, `is_replex` | `density_maps.py`, `ion_counts.py`, `pipeline.data`, `paper/labels.py` (`simstart`) |
| `density` | map families, `load_blocks`, `load_motif_maps`, `group_means`, `half_maps`, `reference_maps`, `masks` (9CBU RNA, core, core phosphates, shells), `motif_coords`, `motif_voxels`, `motif_values` (local blur), `blur` (GPU if available), `tempfactor_scan`, `best_tempfactor`, `cc_bootstrap`, `mixture_cc_bootstrap` (exact Gram-matrix bootstraps over blocks and half maps, correlations corrected for the reference noise) | `block_maps.py`, `motif_maps.py`, 05, 06 |
| `data` | `load_motifs(system, ion, columns)`, `load_ion_counts(system)`: per-replica tables of all replicas with `replicate`, `replica`, `state` (λ index); `load_occupancy(system, k, ion, lambda_index)`: `compress_motifs` of each replica in the production window (and at λ); `bias_state` | 03, 06 |

| `mg_sampling` module | Content | Used by |
|---|---|---|
| `io` | `read_plumed`, `read_plumed_fes`, `read_wsv`, `to_wsv` | everything |
| `stats` | `edges_to_range`, `finitemin/max`; `block_bootstrap` (classical or bayesian, blocks from `block_id` or `n_blocks`); `bootstrap`, `bayesian_bootstrap` (until 03/05/06/0X are revised) | notebooks, `motifs` |
| `replex` | `ParallelReader` (multi-replica trajectories, `demux` from `bias_index.xvg`), `ParallelAnalysis`, `demux` | `density_maps.py`, 04-Replex, 05, 07 |
| `structure` | `standardize_names`, `reorder_residue_atoms`, `check_alignable`, `wrap_around(_atomgroup)`, `unwrap_sequential` | `density_maps.py`, `motifs`, 05, 06 |
| `motifs` | `IonNucleicAnalysis` and the `ion_motif_analysis` command; `compress_motifs` (per-motif occupancy along a trajectory + motif table), `summarize_motifs` (mean occupancy, bayesian block bootstrap over replicas) | motif files, 03, 06, 07, 0X |
| `tools` | `asunique`, `vectorize_dict_lookup` | 07 |

Removed: `classes` (`MetadSim` moved into `metad/fit_bias.py`), `ermsd`, `ion_motif_analysis`
(merged into `motifs`), unused helpers (`read_xvg`, round-trip counters, Kish ratio,
`read_performance`, `range_to_edges`, `TransformationFromFunction`, `FORCEFIELDS`); `density/`
(old density pipeline and its commands `forward_density`, `align`) and `tools.batched`, 2026-11-27.

## Refactoring implications (preliminary)

- **Hand-edited variables** in prepare scripts are set to the final ranges used, so one call
  per step reproduces all systems (done for `structures/7ez0*`, `plain_md`, `replex`).
- **Density:** done, 05 and 06 use the cryomap maps; `mg_sampling/density/` is removed.
- **`ParallelReader.demux` (fixed 2026-11-27):** it matched frame times with `np.isclose` (default
  `rtol=1e-5`, i.e. ≥ 1 ps beyond 100 ns, with exchanges every ps), then took the row before:
  past 100 ns it used the permutation of 1–2 ps earlier. 25% of the "λ0" frames of the replex
  density maps came from λ1 (mostly) to λ3. Also, after a restart `bias_index.xvg` repeats the rows
  from the checkpoint time (replex/7ez0 replicate 1, 135.671 ns): the later rows are kept now.
  Convention: the state at time t (as in `bias.COLVAR`) is the last row strictly before t; the
  fixed version matches `bias.COLVAR` for every frame of the 4 replicates. Only the density maps
  used it (and 07). To redo: `sbatch --array=0-1 density_maps.slurm <replex system> --overwrite`
  (and with `--align-radius 10 --out-radius 10`), then `block_maps.py --overwrite` and
  `motif_maps.py` for the two replex systems, then 05 and 06.
- **`replex.demux`** (module function, used by 04-Replex): `np.argmin(repindex_times - time)` is
  always 0, so the "matching time" branch only runs at t = 0; the other branch (last row strictly
  before t) is the right convention. Checked 2026-11-27 by demuxing `bias.COLVAR` itself: every frame
  lands in the slot of its λ, except one at the restart of replex/7ez0 replicate 1 (it kept the
  superseded rows); fixed (keeps the rows written after the restart). 04 is off by that one frame
  in 30001 only. Simplify (and vectorize with `np.searchsorted`) when touching it.
- **`replex/remux.sh`** (`gmx trjcat -demux`, → RDFs of 03): checked 2026-11-27, the remuxed λ0
  trajectory has the coordinates of the replica at λ0 in `bias.COLVAR` (48 frames, before and after
  100 ns).