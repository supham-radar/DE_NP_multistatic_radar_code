# MATLAB code for "Detection Performance Optimization for Distributed Multistatic Radar in Dependent K-Distributed Clutter"

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24808244.svg)](https://doi.org/10.5281/zenodo.24808244)

This package reproduces every numerical result of the paper: the design of the local thresholds by differential evolution (DE) with randomized Neyman–Pearson (NP) fusion, the common-threshold references (CT+K/N and CT+NP), the comparison with the competing solvers (PSO, CMA-ES, PBPO) and with an exhaustive search, the SCNR needed for PD = 0.80, the survey over random scenarios, the robustness to a wrong SCNR, and the CPU time of the design.

Base MATLAB R2019a or later, no toolboxes, no compiled code. One entry point: `Run_Paper`.

> **Citation.** If you use this code, please cite the paper and the archived code: Zenodo, DOI [10.5281/zenodo.24808244](https://doi.org/10.5281/zenodo.24808244) (all versions; it resolves to the latest version). The results of the paper were produced with version 1.0.1. The license is MIT (file `LICENSE`).
>
> **Status of this edition.** The self-test (`Run_Paper('test')`) and the trial run (`Run_Paper('smoke')`) are the first things to run on a new computer; see Section 1.

## 0. Requirements

* MATLAB R2019a or later (base installation); Windows, Linux or macOS. No Parallel Computing, Statistics or Optimization toolbox is used.
* About 2 GB of memory and 1 GB of disk space for the complete study.
* The code runs on one thread. CPU times in Table 3 are taken with one thread.
* No external data: all inputs are in `Config_Paper.m` and `model/paper_cases.json`.

## 1. First run

Make the folder that contains `Run_Paper.m` the Current Folder, then

```matlab
diary('run_log.txt')     % optional: keeps a log that can be sent with a bug report
Run_Paper('test')        % numerical self-tests, a few minutes
Run_Paper('smoke')       % every stage with tiny budgets, about 1 hour
```

`Run_Paper('smoke')` runs the complete pipeline (all stages and the report) with 2 generations, 2 seeds, 2 scenarios and a coarse exhaustive grid. Its numbers are **not** results; its purpose is to show that every stage runs on this computer before the long run is started. Its files are in `results/v5/smoke/`.

## 2. Reproduce the paper

```matlab
Run_Paper('full')        % all stages in the order of the table below; resumable
```

or one stage at a time (the order matters only for `pd08`, which must precede the stages marked "needs pd08"):

```matlab
Run_Paper('scnr'); Run_Paper('pd08'); Run_Paper('solvers'); Run_Paper('exhaustive');
Run_Paper('budget'); Run_Paper('random'); Run_Paper('mismatch'); Run_Paper('timing');
Run_Paper('audit'); Run_Paper('report');
```

A stage that was interrupted can simply be called again: finished runs and scenarios with identical settings are reused. Results are written to `results/v5/<stage>/` inside the code folder; use `Run_Paper('full',struct('results_dir','D:\my_results'))` to choose another place.

### Which command gives which item of the paper

| Item of the paper | Command | Main output (in `results/v5/`) |
| --- | --- | --- |
| Figure 4, Table 2 (SCNR for PD = 0.80, Δ1, Δ2, Δtot) | `Run_Paper('scnr')` | `scnr/scnr.csv`; `report/table2_crossings.csv` |
| Operating point of every configuration | `Run_Paper('pd08')` | `pd08/operating_points.csv` |
| Table 1 (solvers against the best known PD) | `Run_Paper('solvers')`, `Run_Paper('exhaustive')` | `solvers/table1.csv`, `solvers/solver_runs.csv`, `exhaustive/exhaustive.csv` |
| Convergence curves, larger budget (Section 4.2) | `Run_Paper('solvers')`, `Run_Paper('budget')` | `solvers/<case>/alpha_*/convergence.csv`, `budget/` |
| Figure 5 (random G1 scenarios) | `Run_Paper('random')` | `random/random_N5.csv`, `random/random_N10.csv` |
| Figure 6 (mismatch of the SCNR) | `Run_Paper('mismatch')` | `mismatch/mismatch.csv`, `mismatch/mismatch_designs.csv` |
| Table 3 (CPU time) | `Run_Paper('timing')` | `timing/timing_de.csv`, `timing/timing_counting_repeated.csv`, `timing/timing_platform.json` |
| Checks of the final designs | `Run_Paper('audit')` | `audit/endpoint_audit.csv`, `audit/audit_summary.csv` |
| All tables and figure data in one folder | `Run_Paper('report')` | `report/` (small CSV files, quick-look PDFs) |

`report/` collects the data behind every table and figure of the paper in small CSV files. It is the folder to keep or to send.

### Stages

| Stage | What it does | Needs | Time* |
| --- | --- | --- | --- |
| `scnr` | SCNR sweep (G1 N=5, 10: −6…+8 dB; G2 N=5: −6…+6 dB, step 2 dB) at α0 = 10⁻⁶: 20 DE runs per point, CT+K/N and CT+NP | – | 1.5–2.5 h |
| `pd08` | Strongest-receiver SCNR at which DE reaches PD = 0.80, for the 7 configurations of Table 1, with three pilot seeds (101–103) | `scnr` (only a starting point) | 15–30 min |
| `solvers` | DE, PSO, CMA-ES (20 seeds in every configuration, G1 and G2) and PBPO (one deterministic run from the CT+NP design) at equal budget 6N(240+1) evaluations; best known PD and gaps (Table 1) | `pd08` | 1.5–2 h |
| `exhaustive` | Grid search of the local thresholds, N = 5, G1, α0, refined and polished; reference of Table 1 | `pd08` | 10–40 min |
| `budget` | DE with 960 instead of 240 generations, N = 10, G1, α0 (6 seeds) | `pd08` | 10–20 min |
| `random` | 150 random G1 scenarios for each of N = 5 and N = 10: SCNR for PD = 0.80 with CT+K/N, CT+NP and DE+NP (Figure 5) | – | about 10 h |
| `mismatch` | PD of the designs of CT+K/N, CT+NP and DE+NP (3 runs) when the actual SCNR differs by −6…+6 dB (Figure 6) | `pd08` | 10–20 min |
| `timing` | CPU time of the DE+NP design and of the CT+K/N calibration (Table 3) | `pd08` | 5–10 min |
| `audit` | Fresh integration of selected final designs | `solvers` | few minutes |
| `report` | Collects tables and figure data | any | seconds |

\*Estimates for one thread of a desktop processor (Intel Core i7-12700F class), from the CPU times measured for one DE run of 240 generations (about 1 s for N=5 G1, 10 s for N=10 G1, 19 s for N=5 G2, including the final check). They are not measured for the stages added in this edition; the actual times are printed in the log. `random` dominates the total (about 15 h for `full`). It can be split over several MATLAB sessions (Section 4).

### Options

`Run_Paper(stage,options)` accepts a structure with, among others:

| Option | Stages | Meaning |
| --- | --- | --- |
| `results_dir` | all | Folder of the results (default `results/v5` in the code folder) |
| `case_id`, `alpha` | `scnr`, `pd08`, `solvers` | Only this scenario (`'N5_G1'`, `'N10_G1'`, `'N5_G2'`) or false-alarm level |
| `seeds` | `solvers`, `budget`, `scnr`, `mismatch` | Number of seeds (replaces the default) |
| `generations` | stages with a search | Number of generations of the search |
| `search_level` | all stages (the sweep uses level 0 unless given) | Multiplies the Sobol points of the G2 search integrals by 2^level; use another `output_dir` |
| `scenario_first`, `scenario_last`, `n_scenarios`, `stations` | `random` | Range of the random scenarios and receiver counts |
| `stages` | `full` | Cell array of the stages to run |
| `output_dir` | single stages | Other output folder |

Examples: `Run_Paper('solvers',struct('case_id','N5_G1','alpha',1e-6,'seeds',3))` (quick look at one row of Table 1); `Run_Paper('full',struct('stages',{{'mismatch','timing'}}))`.

## 3. What is computed

**Model.** Swerling-I target in K-distributed clutter, square-law detection at each receiver; every receiver makes a one-bit local decision against its own threshold, and the fusion center combines the decision words with a randomized NP rule. The dependence between the receivers is modeled by a Gaussian copula with correlation matrix R0 under H0 and R1 under H1.

* **G1**: equicorrelated matrices; the joint word probabilities are computed with 128-point Gauss–Hermite quadrature.
* **G2**: non-uniform matrices; scrambled Sobol points with stratified sampling under H0 (2^10 points under H0, 2^11 under H1 in the search).

The scenarios are in `model/paper_cases.json` (N = 5 and 10, G1; N = 5, G2). SCNR shifts move the SCNR of all receivers together; the differences between receivers, the shape parameters and the correlation matrices stay fixed.

**Design variable and objective.** The search variable of receiver i is the logit of its local false-alarm probability, in [−32, 20]. For every candidate vector the NP rule is fitted again at α_work = 0.999·α0, and the objective is the resulting PD. Every final design is then checked independently (`paper_postcheck.m`): local probabilities by adaptive quadrature, joint probabilities with different integration points, and the fusion rule kept fixed. All PD values reported are checked values.

**Solvers** (equal budget 6N(240+1) evaluations, same random initial population):

* DE/rand/1/bin, F = 0.7, CR = 0.5;
* PSO, global-best, w = 0.5, c1 = c2 = 2, maximum speed 0.4 of the range;
* CMA-ES with restarts of increasing population size (IPOP), first population 6N, σ0 = 13, starting from the best member of the initial population;
* PBPO: receiver-by-receiver line search (33 points, window 8 halved when a sweep brings no gain), deterministic, started from the CT+NP design.

**Operating point.** In `pd08` the strongest-receiver SCNR is adjusted by a secant search in logit(PD) until the mean checked PD of the three pilot DE runs (seeds 101–103, not used elsewhere) is within 0.01 of 0.80.

**Table 1.** The best known PD of a configuration is the largest checked PD over all runs of DE, PSO, CMA-ES and PBPO; the gap of a solver is 100·(best known − mean checked PD of its runs), in percentage points.

**Random scenarios (Figure 5).** Scenario k of N receivers is generated from the seed `20260 + 1000·N + k` (`model/random_g1_scenario.m`): shape parameters ν log-uniform in [0.5, 100], SCNR spread U[0, 12] dB, ρ0 ∈ [0.3, 0.9], ρ1 ∈ [0.1, ρ0], CNR 10. The SCNR for PD = 0.80 is found by secant steps in logit(PD) for CT+NP and CT+K/N (tolerance 2·10⁻⁴) and, for DE+NP, with one DE run (seed 101) per trial SCNR, interpolated between the two trials nearest to 0.80.

**Mismatch (Figure 6).** The designs obtained at the operating point are kept (thresholds and fusion rule); the SCNR of all receivers is shifted by δ = −6, −4.5, …, +6 dB; PFA does not change, PD is evaluated again. Before the shift, every design is checked with `paper_postcheck` at the design SCNR; a common-threshold design that does not meet PFA guard ≤ α0 in this check is given the smallest common threshold that meets it (version 1.0.1; the original and the used thresholds are in `mismatch_designs.csv`).

All numerical settings are in `Config_Paper.m`, with comments.

## 4. Practical notes

* **Splitting `random`.** Several MATLAB sessions can work on the same results folder at the same time on different ranges, for example `Run_Paper('random',struct('stations',5))` in one session and `Run_Paper('random',struct('stations',10,'scenario_first',1,'scenario_last',75))` and `…'scenario_first',76,'scenario_last',150…` in two others. Each scenario is a separate file. After all sessions have finished, call `Run_Paper('random')` once more: it reuses the saved scenarios and writes the CSV files.
* **Failed scenarios.** If a random scenario fails, a warning is printed and the scenario is saved as not accepted (`ok = 0`); the other scenarios continue. Call the stage again to retry (delete the file `random/N*/scenario_*.mat` of that scenario first).
* **Reuse of results.** A saved run is reused only if all its settings (scenario, SCNR, integration, seed, solver parameters, initial population) are identical; otherwise the code stops and says so. To start from nothing, use an empty `results_dir`. After changing an operating point (`pd08`), use a new `results_dir` for the stages that depend on it.
* **Numerical differences.** Sobol scrambling and floating-point summation can differ between MATLAB versions and processors, so recomputed values agree with those of the paper to the printed precision, not bit for bit. CPU times depend on the computer; `timing_platform.json` records it.
* **Sending results back.** The folder `results/v5/report/` (a few MB), the log written by `diary`, and `results/v5/pd08/operating_points.csv` are what is needed to update the paper.

## 5. Layout of the package

| Path | Contents |
| --- | --- |
| `Config_Paper.m` | All settings (scenarios, α levels, budgets, solver parameters, seeds, paths) |
| `Run_Paper.m` | Entry point: stages and options |
| `model/` | Local detector (`local_detection.m`), copula fusion and NP rule (`fusion.m`), objective (`design_model.m`), scenarios (`scenario_gaussian_pair.m`, `paper_cases.json`), random scenarios (`random_g1_scenario.m`), operating point (`apply_operating_point.m`), Sobol points |
| `optimization/` | `de_rand_1_bin.m`, `pso_gbest.m`, `cmaes_ipop.m`, `pbpo_line_search.m`, `eval_budget.m`, `initial_population.m`, `calibrate_baselines.m` (CT+K/N and CT+NP) |
| `experiments/` | One file per stage (`run_scnr_experiment.m`, `run_pd08_experiment.m`, `run_solver_study.m`, `run_exhaustive.m`, `run_main_experiment.m` (budget and search runs), `run_random_experiment.m`, `run_mismatch_experiment.m`, `run_baselines.m`) and helpers (`make_report.m`, `sweep_crossings.m`, `secant_logit.m`, `cached_references.m`, …) |
| `verification/` | `paper_postcheck.m` (independent check), `run_audit.m`, `tests/run_tests.m` |

## 6. Citation and license

Please cite the paper (reference to be added at publication) and the archived code:

> Pham DS, Pham VH, Ta CH (2026) Detection performance optimization for distributed multistatic radar in dependent K-distributed clutter, MATLAB code. Zenodo, version 1.0.1. https://doi.org/10.5281/zenodo.24808244

- DOI of all versions (always resolves to the latest version): [10.5281/zenodo.24808244](https://doi.org/10.5281/zenodo.24808244)
- The DOI of each version is listed on the Zenodo record (version 1.0.0: [10.5281/zenodo.24808245](https://doi.org/10.5281/zenodo.24808245)). The results of the paper were produced with version 1.0.1.

See also `CITATION.cff` ("Cite this repository" on GitHub). License: MIT (file `LICENSE`).

## 7. Version history

* **1.0.1** – `Run_Paper('mismatch')` (Figure 6) checks every design with `paper_postcheck` at the design SCNR before the SCNR is shifted. The common-threshold references of the G1 scenarios are calibrated with the deterministic G1 check of `calibrate_baselines`; in version 1.0.0 the CT+K/N design for N = 10, G1 exceeded the acceptance criterion of `paper_postcheck` by 0.04 %. Such a design now gets the smallest common threshold that meets the criterion, and `mismatch_designs.csv` lists the original and the used thresholds. The other stages are unchanged.
* **1.0.0** – first release.
