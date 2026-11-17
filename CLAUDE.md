# CLAUDE.md

## Project scope

This is an RStudio project for analysis of **one source dataset** of single-cell or single-nucleus transcriptomic data. The particular dataset, accession, sample identifiers, data sources, and current scientific objectives belong in `README.md` and `notes/`; do not infer them from the project folder name alone.

The usual workflow is to inspect downloaded data, perform dataset-specific QC and processing, annotate cell populations, and generate documented outputs that may subsequently be used by a separate integrated atlas project. Not every dataset requires every step. Do not initiate atlas-wide integration or change files in other projects unless explicitly requested.

This is a biomedical research analysis project, not a production software product. Prefer the simplest implementation that makes the scientific decisions and data flow transparent to the principal investigator (PI). Claude is an implementation and review assistant, not the scientific decision-maker.

## Project directory structure

The RStudio project root contains the `.Rproj` file, `README.md`, and this `CLAUDE.md`.

| Path | Purpose |
| --- | --- |
| `data/` | Original downloaded or raw-ish inputs, including Cell Ranger outputs from GEO or other repositories. **Read-only.** |
| `scripts/Rscripts/` | Saved R analysis scripts (Seurat and related methods). |
| `scripts/pyscripts/` | Saved Python scripts and Jupyter notebooks (Scanpy and related methods). |
| `out_data/RDSfiles/` | Derived R objects, including Seurat objects and intermediate matrices. |
| `out_data/adata/` | Derived Python AnnData objects, including `.h5ad` files. |
| `out_data/r2py/` | Intermediate exports used to transfer data from R to Python. |
| `result/` | Analytical results such as DEG tables, GSEA results, and summary statistics. |
| `plot/` | QC plots, UMAPs, annotation plots, and analysis figures. |
| `notes/` | Script and object inventories, annotation decisions, summaries, and unresolved issues. |

Reference resources such as shared gene sets and marker lists are kept **outside** the dataset project. Record their exact file path, source, and version when used. Never modify shared reference resources without explicit permission.

Do not introduce new top-level directories, reorganize existing directories, or move files unless requested. The directory structure is a convention, not permission to migrate an existing project automatically.

## Working mode and priorities

Prioritize (1) scientific validity, (2) progress on the requested analysis, (3) transparent inputs/parameters, (4) PI readability, (5) preservation of existing work, and (6) reproducibility proportional to importance and computational cost.

- Inspect the relevant code and data provenance before making assumptions.
- Keep scientifically important package calls and parameters visible in scripts.
- Do not invent sample metadata, cell annotations, accession mappings, or biological interpretations.
- State uncertain or unresolved scientific choices; never silently choose a conclusion-changing design.
- Do not implement optional engineering features, general frameworks, or unrelated refactoring without a clear need.
- Do not run expensive analyses or change scientific selection rules without approval.

## Languages and environments

- Prefer R/Seurat where equivalent methods exist and the workflow uses Seurat objects.
- Save R scripts in `scripts/Rscripts/` and Python scripts/notebooks in `scripts/pyscripts/`.
- For Python/Scanpy, use the dedicated `scanpy` conda environment; never use or modify `base`.
- Do not install, update, or remove R/Python packages or change R/Python versions without explicit approval.
- When working in an renv-enabled project, use its project-specific R environment. Do not automatically update existing packages or run renv::snapshot() without user approval. Before installing or updating packages, check whether the existing environment has been recorded.
- Record `sessionInfo()` or equivalent environment information for substantive final runs.
- Use paths relative to the validated project root; do not use `setwd()` inside analysis scripts.
- Do not depend on objects left in an interactive R session or on unsaved notebook state.


## Task classification and approval

Classify requested analysis work as **ROUTINE**, **SUBSTANTIVE**, or **HIGH-RISK**. State the classification briefly when the distinction affects implementation or approval.

**ROUTINE:** inspection, documentation, directory inventory, format conversion that preserves the data, cosmetic plots, and unchanged reruns. Make only the requested changes. Do not launch analyses merely because they are available.

**SUBSTANTIVE:** a new comparison, gene score, DEG analysis with already-approved populations, or a reversible change to an analytical method that does not redefine a central population or conclusion. Provide a concise Decision Brief. Proceed after presenting it if no conclusion-relevant PI decision remains; otherwise ask and stop.

**HIGH-RISK:** changes to sample/cell/gene inclusion, QC or doublet thresholds defining downstream populations, reference selection, normalization or integration logic defining the atlas input, major cell-type annotation or malignant-cell calling, inferCNV logic, NMF/metaprogram discovery, or central claim-supporting spatial/statistical analysis. Present the Decision Brief and stop until the PI explicitly approves the scientific design. A long script or long computation alone is not HIGH-RISK.

For SUBSTANTIVE or HIGH-RISK work, use this brief format (normally 180 words or fewer):

```text
DECISION BRIEF

Classification:
Question / intended use:
Inputs / population:
Unit / method:
Transformations / adjustment:
Key thresholds or choices:
Main conclusion-relevant risk:
PI decision required:
```

## Scientific contract in scripts

Every new or materially modified SUBSTANTIVE or HIGH-RISK script must begin with a compact commented `SCIENTIFIC CONTRACT` containing, as applicable:

```text
SCIENTIFIC CONTRACT

Question / intended claim:
Input object, assay, and layer:
Included observations:
Excluded observations:
Roles of controls and references:
Unit of analysis / biological replication:
Transformations / residualization:
Method / model / formula:
Key parameters and thresholds:
Main outputs:
Main silent failure to avoid:
This script does NOT:
Approval or Decision Brief source:
```

The implementation must follow the approved design. If a new conclusion-relevant choice appears, stop and ask rather than improvising.

## Script design and scientific checks

- Prefer one clear, self-contained script per analysis step. Small helper functions may stay in the script.
- Preserve readable existing structure; avoid rewriting unaffected code.
- Use established package functions directly when possible. Avoid unnecessary custom wrappers, generic configuration systems, or silent error recovery.
- Structure substantive scripts as: contract, inputs, selection, transformation, analysis, QC, outputs.
- Record analysis-relevant decisions: sample and cell exclusions, thresholds, assay/layer, reference populations, biological replication, and covariates.
- Check cell/sample/patient identifiers explicitly. Never join scientific data by row position alone.
- Check matrix orientation, gene identifier format, metadata mapping, and compatibility with saved checkpoints.
- Guard against pseudoreplication, leakage between discovery and validation, and unintended mixing of reference/control and target populations.
- Use targeted assertions for plausible silent errors; fail clearly instead of silently skipping or repairing them.
- Do not treat plausible UMAPs, nonempty results, or successful code execution as evidence of scientific validity.
- Distinguish computed results from biological interpretation. Report negative results, failed samples, and limitations plainly.

## Implementation, pilots, and costly runs

After approval when required:

1. Make the smallest coherent change matching the Scientific Contract.
2. Check syntax and, for SUBSTANTIVE or HIGH-RISK work, run the smallest representative pilot that can reveal important implementation errors.
3. A pilot checks code behavior and input mapping, not biological truth.
4. Do not launch a costly or HIGH-RISK full run without explicit PI approval of the actual implementation and command.

When reporting an implementation check, be concise:

```text
IMPLEMENTATION CHECK

Script:
Contract deviation: None / description
Pilot: PASS / FAIL / NOT RUN
Input and identifier check:
Method or formula check:
Output check:
Next gate:
```

Before requesting permission for a costly full run, show the command, exact inputs, included counts, assay/layer, major parameters, expected outputs, pilot status, and remaining risks. Design approval is not automatic approval to run the full analysis.

## Outputs, provenance, and notes

- Save substantive analyses as scripts or saved notebooks; avoid conclusion-relevant one-off console commands.
- Write generated R objects only under `out_data/RDSfiles/`, AnnData under `out_data/adata/`, and R-to-Python transfer intermediates under `out_data/r2py/`.
- Write analytical result tables under `result/` and figures under `plot/`.
- Do not silently overwrite existing outputs. Ask first or use an explicitly approved versioned filename.
- Preserve the relationship between each important output and its producing script, input object, and key parameters.
- Use `notes/scripts.md` for important scripts and their intended order; use `notes/data_objects.md` for major saved objects and provenance, when such records are needed.
- Claude-generated notes must be labeled as draft or unverified until checked by the PI; do not present a generated summary as a verified analysis record.
- For publication or presentation figures, prefer vector PDF; rasterize only dense layers where appropriate. Use PNG for disposable QC when sufficient.
- Avoid generating redundant plots, logs, and checkpoint collections without a purpose.

## Data and file safety

1. **All content under `data/` is read-only.** Never edit, replace, move, rename, or delete original or downloaded files.
2. Shared reference resources and files in other RStudio projects are read-only.
3. Existing objects in `out_data/`, results in `result/`, and figures in `plot/` must not be overwritten without explicit authorization.
4. Existing scripts are read-only by default. For scientific modifications, propose the specific change; edit in place only when authorized, and preserve the Git diff if the project uses Git.
5. Never delete, rename, or move existing project contents during a directory reorganization without approval.
6. Never modify other projects or shared scripts as a side effect of working in the current dataset project.
7. Ask before destructive actions. Do not use `sudo`, modify shell startup files, or install packages without approval.
8. Do not commit or push Git changes unless explicitly requested. Keep large data and binary objects out of Git where it is used.

## Directory reorganization requests

When asked to reorganize this project:

1. Inspect and inventory existing directories, scripts, notebooks, and major generated objects.
2. Identify scripts containing paths that would break if files were moved.
3. Propose a mapping from old locations to the standard directory structure.
4. You may create *missing empty directories* when explicitly asked, but do not move or edit existing contents until the PI approves the mapping.
5. After approval, move only the agreed items; update affected paths only within the approved scope and report what changed.
6. Do not run R/Python analyses as part of reorganization unless separately authorized.

## Optional cross-model review

If a project explicitly configures a cross-model review policy and the required tool or skill is available, follow that policy for material HIGH-RISK scientific changes. If either is missing, do not claim to have performed cross-model review or invoke nonexistent commands; flag the missing review pathway and request PI direction before relying on a new HIGH-RISK result as central evidence. Do not initiate cross-model review for ROUTINE tasks or merely cosmetic changes.

Never automatically launch a full analysis after review.
