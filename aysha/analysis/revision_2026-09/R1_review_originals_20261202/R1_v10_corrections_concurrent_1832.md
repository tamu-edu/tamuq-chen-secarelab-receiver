# R1 corrections to v10

Covers actions **E7**, **F1** to **F4**, and adds two findings, **F6** and the closed status of the
section-B grammar list. Answers editor comment **E4** and reviewer comment **R2-1** in part.
Baseline is `R0 manuscript_v10.docx`, read with all tracked revisions accepted.

Nothing here has been applied. Each item gives the string as it stands in v10 and the proposed
replacement.

## 1. Numerical inconsistencies

### F1. The pooled Nusselt correlation mixes the two fits

Section 4.2, display equation. v10 reads

    Nu_app = (3.14 +/- 0.11)x10^-4 Re_nom^1.472,   r2 = 0.968,  n = 15

The archive gives two distinct fits:

| Fit | prefactor | exponent | r2 | regression SE |
| --- | --- | --- | --- | --- |
| pooled, all fifteen runs | 3.139e-4 | 1.4445 | 0.9684 | 0.0724 |
| grouped, common slope, per-configuration prefactor | three prefactors | 1.4724 | 0.9993 | 0.0114 |

The displayed equation therefore carries the pooled prefactor, the pooled r2 and the pooled n with
the grouped exponent. Table 4 of the same document gives 1.444 against the 3.14e-4 prefactor,
Table 5 gives 1.444 for the adopted wall-quadrature reduction, and the Figure 4a annotation prints
both fits correctly, so the equation disagrees with three other places in the same manuscript.

Proposed replacement, keeping the pooled fit as the displayed one:

    Nu_app = (3.14 +/- 0.11)x10^-4 Re_nom^1.444,   r2 = 0.968,  n = 15

Source: `outputs/results.json`, key `nusselt`, fields `prefactor`, `exponent`, `r2`,
`stderr_exponent`, `n`, `grouped.exponent`, `grouped.r2`, `grouped.stderr`.

### F2. The Song comparison quotes the grouped exponent

Section 5.2 reads "and our 1.472 over Re = 23-94 falls within that range". The comparison is with
measured porous-media correlations of the same pooled kind, and Table 5 gives 1.444 for the
adopted reduction, so quoting 1.472 here while Table 5 gives 1.444 is inconsistent.

Either value is defensible on its own. What is not defensible is using different bases in the
equation of F1, in this sentence and in the conclusions. Choose one and apply it to all three.
Note that conclusion paragraph one currently reads `Re_nom^(1.472 +/- 0.011)`, which is the
grouped fit quoted with the grouped standard error and is internally correct, so if the pooled
basis is chosen for F1 and F2 the conclusion should state explicitly that it quotes the grouped
correlation.

## 2. Abstract

### F3. A garbled sentence and a missing terminal period

v10 reads

> Heat exchange is limited at assembly rather with the apparent Nusselt number lying one to two
> orders below the laminar duct value, and the effective capacitance of 275 +/- 38 J K-1 is six to
> seven times that of the bare monolith.

A phrase has been lost. Proposed replacement:

> Heat exchange is limited at the assembly scale rather than in the channel, the apparent Nusselt
> number lying one to two orders below the laminar duct value, and the effective capacitance of
> 275 +/- 38 J K-1 is six to seven times that of the bare monolith.

The abstract also ends without a full stop, after "validated against gas and solid transients at
several depths". Add the period.

One further sentence is worth rereading rather than replacing:

> Conventional validation data affect the efficiency estimates because the choice of thermocouple
> taken to represent the solid alone shifts the identified Nusselt prefactor 29.7-fold and the
> effective capacitance from 122 to 281 J K-1.

The identifiability result concerns the identified coefficients rather than the efficiency
estimates, and the efficiency spans come from the irradiance closure of section 4.6, which is a
separate matter. A reading closer to the result would be that conventional validation data do not
determine the identified coefficients, since the choice of thermocouple alone shifts them by those
amounts.

## 3. Grammar and typography, rechecked against v10

The twenty-seven items of section B of `submission_check_v6.md` were string-searched against the
v10 text with revisions accepted. The manual v7 to v10 editing closed all but two.

| Item | Status in v10 | Action |
| --- | --- | --- |
| B01 He et al. (2023) states | closed | none |
| B02 models ... signals | closed | none |
| B03 Second, presents | closed | none |
| B04 Of which, three probes | closed | none |
| B05 as a systematic rather than a detail | closed | none |
| B06 the sensors readings | closed | none |
| B07 has be devised | closed | none |
| B08 assist on discriminating | closed | none |
| **B09 for repeatability check** | **present** | insert the article: "retained in the dataset for a repeatability check" |
| B10 Dependencies on additional, ... | closed | none |
| B11 but not explicit transport coefficients and transferable | closed | none |
| B12 rather calling it a Prandtl number | closed | none |
| B13 allow identification | closed | none |
| B14 missing period after (see Data Availability section) | closed | none |
| B15 more than one reduction paths | closed | none |
| B16 referred as estimator choice | closed | none |
| B17 conjuction | closed | none |
| B18 environment , with | closed | none |
| B19 separately : | closed | none |
| B20 as function of length | closed | none |
| B21 one of main contributions | closed | none |
| B22 and of heterogeneous monolith models | closed | none |
| B23 mean-air-temperature ... named a principal suspect | closed | none |
| B24 but that the standard | closed | none |
| **B25 and ours apparent and wall-referenced** | **present** | insert the verb: "and ours is apparent and wall-referenced" |
| B26 behaviour and sign, a transfer-unit count | closed | none |
| B27 second, the nearest published measurements | closed | none |

### F4. The repository placeholder, closed

The `<mark>give github</mark>` placeholder is gone. The Data Availability section of v10 reads
"available at the public repository https://github.com/auth-transp/transp-receiver." Confirm that
the repository is set to public before resubmission, which `SUBMISSION_STATE.md` section 4 records
as unverified.

## 4. New finding

### F6. The pinned Julia environment carries no project_hash (downgraded)

**This item was overstated when first written and is corrected here.** The original text said that
`make_figures.jl` cannot run against the manifest as shipped and that a reviewer trying the
reproduction package would hit the failure at the figure step. The author then ran
`R1_make_figures.jl` on a networked machine without repairing anything, and it completed and wrote
every figure. The strong claim is therefore withdrawn.

What remains verified, by reading the file rather than by running it:

- `Manifest.toml` pins 149 packages and carries no `project_hash`.
- `ConstructionBase` 1.6.0 names `IntervalSets` as a weak dependency and `ADTypes` names
  `EnzymeCore`, and neither has an entry of its own in the manifest.

What was wrongly inferred from that. Loading the environment in the analysis sandbox raised

    Invalid manifest format. `ConstructionBase=187b0558-2788-49d3-abe0-74a17ed4e7c9`'s
    dependency on `IntervalSets` is ambiguous.

during `PythonCall` initialisation, and I attributed it to the manifest alone. The sandbox has no
network, so CondaPkg could not build the project-local Python environment that `PythonPlot`
requires, and the error arose on that path. On the author's machine CondaPkg built it, which the
new `.CondaPkg` directory in this folder records, and the manifest parsed without complaint. The
missing weakdep entries are therefore not a barrier to running the package on a networked machine.

The action that survives is the smaller one `SUBMISSION_STATE.md` section 4 already carried: the
manifest has never been stamped by a resolve, so its internal consistency is asserted rather than
demonstrated, and `project_hash` is absent. Running

    julia --project=. -e 'using Pkg; Pkg.resolve()'

in the repository environment stamps it and confirms the pinned set. `R1_fix_manifest.jl` does this
non-destructively and reports what moves. It is no longer a blocker for anything, only an item of
reproduction hygiene before the package is cited in a resubmission.

One practical consequence worth stating in the README, since it is now evidence rather than
conjecture: the first run of `make_figures.jl` requires network access, because CondaPkg builds the
matplotlib environment at that point. `README_repository.md` already notes that a machine without
network fails there rather than in the reduction, and the sandbox result confirms it.

## 5. Carried open item

### F5. The radiation-conduction number reference conductivity

Unchanged from `R1_corrective_actions.md`. `receiver_reduction.jl` computes `N_rc` on the gas
conductivity, giving 1.53 to 5.57, while sections 4.2 and 5.2 read the group as a statement about
the solid; referenced to `K_SIC` = 40 it is 1.7e-3 to 9.8e-3 and the attribution reverses from
radiation to web conduction. This is a decision, not a correction, and it is more exposed this
round because section 5.2 uses the group as the lateral stabilising conductance in the argument
R1-1 and R2-4 probe.
