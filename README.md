# Cartograph

[![Preprint](https://img.shields.io/badge/ChemRxiv-10.26434%2Fchemrxiv.15014540-b31b1b)](https://doi.org/10.26434/chemrxiv.15014540/v1)
[![Licence: BSD-3-Clause](https://img.shields.io/badge/Licence-BSD--3--Clause-blue)](LICENSE)

**An interactive, no-code web application for the visual assessment of molecular shape, chemical space and physicochemical properties — for combinatorial chemistry and beyond.**

Cartograph is a free, open-source web application, available as a hosted website or to run on your own computer, that brings three established cheminformatic analyses together behind a single browser interface: principal-moments-of-inertia (PMI) shape plotting, UMAP chemical-space mapping, and physicochemical-property profiling. A chemist draws a scaffold in an embedded structure editor, assigns building-block libraries or specific functional groups to its attachment points, and enumerates a virtual library — without writing any code. Every plot and molecule image exports as a publication-ready figure.

The tool is aimed at DNA-encoded library (DEL) designers, synthetic methodologists, medicinal chemists, and educators. Its contribution is **integration and accessibility** rather than new methodology: shape, chemical-space, and property analyses in one place, coupled to a building-block organisation that mirrors the reactions chemists actually run, with the methodological choices (a shared conformer protocol, a single joint UMAP fit) enforced so the resulting comparisons are valid.

---

## Table of contents

- [Highlights](#highlights)
- [The three tools](#the-three-tools)
  - [PMI Plot Tool](#1-pmi-plot-tool--molecular-shape)
  - [UMAP Plot Tool](#2-umap-plot-tool--chemical-space)
  - [Physicochemical Properties Tool](#3-physicochemical-properties-tool)
- [Shared features](#shared-features)
- [Reference datasets](#reference-datasets)
- [Fragment & building-block libraries](#fragment--building-block-libraries)
- [Data provenance](#data-provenance)
- [Reproducibility & methods](#reproducibility--methods)
- [Installation](#installation)
- [Running the app](#running-the-app)
- [Project structure](#project-structure)
- [API reference](#api-reference)
- [Configuration & resource limits](#configuration--resource-limits)
- [Troubleshooting](#troubleshooting)
- [Tech stack](#tech-stack)
- [Live demo](#live-demo)
- [Data handling](#data-handling)
- [Citing Cartograph](#citing-cartograph)
- [Licence](#licence)

---

## Highlights

- **Zero-install, no-code, browser-based.** Use the hosted version in any modern browser, or run the same version on your own machine with one Docker command; no programming required.
- **Three analyses, one interface.** Shape (PMI), chemical space (UMAP), and physicochemical properties, each on its own page with a shared design language.
- **Draw and enumerate.** Sketch a scaffold with R-group attachment points in an embedded Ketcher editor, pick building-block libraries, and generate a virtual library on the spot.
- **Compare against curated reference sets.** Overlay your compounds on approved drugs, natural products, ZINC22, GDB, NCI Open, DEL, and kinase-DEL datasets.
- **Publication-ready output.** Fine-grained control over fonts, colours, axes, legends, and titles; export as SVG, PNG, or PDF — individually, combined into a grid, or all at once.
- **Reproducible by design.** Fixed seeds, a shared conformer protocol, enantiomer canonicalisation, and a single joint UMAP fit make comparisons valid and repeatable.

---

## The three tools

Cartograph opens on a landing page (`start.html`) with three cards, each carrying an in-app "ℹ" explainer written in plain language for non-specialists.

### 1. PMI Plot Tool — molecular shape

Visualises molecular shape using **Principal Moments of Inertia**. Each molecule is plotted as a point inside the classic **Rod–Disc–Sphere triangle** (NPR1 vs NPR2), so you can see at a glance how rod-like, disc-like, or spherical (3D) your compounds are.

- **Rod–Disc–Sphere triangle** with configurable corner labels and positions.
- **Top 5 % and Top 10 % spherical region overlays** — a spherical-triangle calculation that highlights the most 3D region of a reference dataset.
- **Single-molecule and bulk PMI scoring** from drawn structures, pasted SMILES, or loaded CSVs. Conformer generation is the slow part, so PMI runs are capped by the deployment profile: **200** molecules per run, per cycle and per CSV upload on the hosted (`web`) instance, **1000** on a local (`full`) install.
- **Streaming bulk enumeration with live progress and a cancel button** (NDJSON stream; aborting the request stops the server mid-run).
- **R-group enumeration ("Enumerate & Score").** Draw a scaffold with R groups, assign fragment libraries, and plot the enumerated products directly on the triangle.
- **"Most 3D Products" enumeration.** Draw a scaffold with a *single* R group, select building blocks and a single reaction class, and the tool exhaustively enumerates one product per building block, 3D-scores every product, and ranks them by proximity to the sphere apex (NPR1 = 1, NPR2 = 1). Results appear in a ranked table and gallery so you can pick the most three-dimensional options.

**Shape metrics.** A saved-cycle CSV includes each molecule's conformer SD (`npr_sd`, the combined spread √(SD(NPR1)² + SD(NPR2)²)) and its distances to the rod, disc and sphere corners (`dist_rod`, `dist_disc`, `dist_sphere`, Euclidean in NPR1/NPR2 space). Clicking a point shows the same values in the Selected Point panel. **View Structures** groups structures by cycle, and each cycle can be sorted by closeness to a corner or by SD. The SD describes the whole conformer ensemble, whichever aggregate (lowest energy or ensemble average) placed the point. Background datasets, and cycles saved before this feature, have no SD (shown as "—") until they are regenerated.

### 2. UMAP Plot Tool — chemical space

Projects molecular fingerprints down to a 2D "map of chemical neighbourhoods". Structurally similar molecules sit close together, so a molecule's neighbours are the compounds most like it. Distances between separate clusters, and the clusters' positions on the map, are layout artefacts and carry no chemical meaning: read the map for which compounds group together, and how your library groups relative to established collections.

- **Joint UMAP embedding** of your cycle molecules together with a chosen background dataset in a single `fit_transform`, so cycle and background share one coordinate frame.
- **Cycle-only mode** to embed just your molecules with no background.
- **Tanimoto similarity strip.** Click any molecule and choose **Set as Tanimoto anchor** to see every other molecule's Tanimoto similarity to it, computed on the same Morgan bit vectors used for the embedding. Clicking a point on the strip selects that molecule on the map; it does not move the anchor.
- **View Structures** shows each cycle's molecules as a gallery of 2D structures.
- **Recalculate on demand** after editing cycles.
- Morgan fingerprints (radius 2, 2048 bits) with the Jaccard metric.

> **Note on interpretation:** UMAP inter-cluster *distances* are layout artefacts; only *local* proximity is meaningful. The tool always uses a joint fit so cycle and background points are directly comparable.

### 3. Physicochemical Properties Tool

Calculates a panel of standard descriptors for every compound and compares their **distributions** across cycles or against reference datasets.

- **Ten descriptors:** molecular weight (MW), cLogP, QED, aromatic rings, rotatable bonds, TPSA, Fsp³, HBD, HBA, and Bertz complexity.
- **Three plot types:** histogram, box plot, and violin plot.
- **Flexible display:** overlaid or side-by-side; background-only, cycle-only, or both.
- **Property selection** with Select All / Deselect All and per-property toggles.
- **R-group enumeration ("Enumerate & Plot")** to profile a virtual library's property distributions. Optional property ranges in the enumeration window discard products outside them as they are generated, so a run keeps sampling until it has the requested number within range (or reports how many it found).
- **Property range filters.** For each cycle, narrow any property to a min–max range; the plots mark the range and a summary counts what falls outside. **Apply filter** removes the out-of-range compounds from that cycle, after a confirmation; nothing is removed until then.
- **View Structures** with a gallery per cycle, sortable by any property, high to low or low to high.
- **Bulk export** of all property panels as SVG, PNG, PDF, combined PNG, or combined PDF.

---

## Shared features

All three tools share a consistent set of capabilities:

- **Ketcher structure editor** (vendored locally) for drawing scaffolds and R-group attachment points.
- **Paste-SMILES modal** for adding molecules without drawing.
- **Cycle management:** up to four colour-coded synthesis cycles, each independently named, styled, populated, and cleared.
- **CSV workflow:** load a CSV of SMILES, save a cycle to CSV, and reload a previously saved cycle (pre-calculated coordinates are read back in without recomputation). A loaded CSV is capped at **1000 rows** (on the PMI tool, its profile's cap `MAX_PMI_PRODUCTS`: **200** hosted, **1000** local); a longer file is not refused — its first rows are loaded and a warning gives both counts.
- **On-the-fly 2D depictions** via an SVG rendering endpoint, with stereo annotations and CoordGen-preferred layout.
- **Extensive plot styling:** fonts and font sizes, plot/page/point colours, opacity, marker size, axis ranges and labels, tick sizes, gridlines, legend, and title — all adjustable from the UI.
- **Export:** every plot exports as **SVG**, **PNG**, or **PDF**; molecule grids can be tiled into a single **combined PNG/PDF**.

### Analysis settings

Three settings are exposed in the UI. Leaving the defaults alone gives
comparable, repeatable results.

- **Advanced: conformer settings** (PMI page) — two rows of the same four
  methods. **Calculation method** sets how your molecules are measured;
  **Background set** sets which precomputed version of the reference dataset
  is drawn behind them.
  - **10 · lowest energy** — generate 10 conformers and use the shape of the
    lowest-energy one; roughly three times faster than 30.
  - **10 · ensemble average** — generate 10 conformers and average NPR1/NPR2
    over all of them; fast, and steadier than picking one conformer.
  - **30 · lowest energy** — generate 30 conformers and use the lowest-energy
    one; the published protocol the original background files were built with.
  - **30 · ensemble average** — generate 30 conformers and average them; the
    default on a full install and the recommended choice for figures.

  Rigid molecules give near-identical points under every method; flexible ones
  can move. For a strict comparison, keep both rows on the same method — when
  they differ, the page says so under the plot. A background set that has not
  been precomputed for a dataset is shown disabled. The calculation method
  applies to molecules calculated from then on: each point records its own, and
  a cycle holding more than one is marked *Mixed*. Saved cycle CSVs carry a
  `pmi_method` column.

- **Sampling** (enumeration window, all three pages) — **Random**, the default,
  draws a fresh sample of building blocks every run, which is what you want for
  exploring what a library can produce. **Seeded** takes a whole number (42 is
  pre-filled) and makes the draw repeatable: the same seed and the same R-group
  libraries pick the same building blocks at each R position. Use it to compare
  two scaffolds on the same building blocks, or to reproduce a figure. Changing
  the libraries, or the functional-group exclusions, changes the pool and so
  the picks. Saved cycle CSVs record the `seed`.

- **Layout** (UMAP page) — **Balanced** (`n_neighbors = 15`) is the default and
  the setting the background layouts were generated at. **Local** (5) keeps
  close analogues together and splits the map into smaller clusters; **Global**
  (30) gives a smoother overall picture. A layout is only offered for a
  background dataset if it has been precomputed (see *Precomputing the trio*);
  options that have not are shown disabled. Fits involving cycle molecules are
  re-run at the chosen setting, and because UMAP cannot use more neighbours
  than there are other points, a small set is clamped — the plot title then
  reports the number actually used. Whichever layout is chosen, nearby points
  are similar molecules and the distance between separate clusters carries no
  chemical meaning.

---

## Reference datasets

Background datasets are **auto-discovered** at startup. Each dataset is a trio of CSVs sharing a common stem in the `Background_Datasets/` directory:

```
{stem}_pmi.csv     NPR1, NPR2 (+ smiles/name for hover)
{stem}_props.csv   MW, clogP, QED, ... (the ten property columns)
{stem}_umap.csv    umap1, umap2, smiles
```

Drop a new trio into the directory and restart — **no code change needed**. Optional display names and dropdown ordering are set in the `DATASET_LABELS` map in `cartograph/datasets.py`; any stem not listed falls back to a title-cased name.

Datasets shipped with the tool include:

| Dataset | Description |
|---|---|
| ChEMBL Approved Drugs | Approved small-molecule drugs |
| ChEMBL Natural Products | Natural-product subset |
| ZINC22 | Purchasable make-on-demand space |
| Generated Database (GDB) | Enumerated small molecules |
| NCI Open | NCI open compound collection |
| Diversity Oriented Synthesis (DOS) DEL | Diversity-oriented DNA-encoded library |
| KinDEL (DDR1, MAPK14) | Kinase-targeted DEL |

> DEL SMILES containing a DNA-tag placeholder atom are stripped and capped with hydrogen before analysis.

**Licences.** The reference collections are third-party data and are not covered by the code's BSD 3-Clause licence. Each keeps its source's terms: ChEMBL (both sets) is CC BY-SA 3.0, GDB-13 is CC BY 4.0, NCI Open is public domain, DOS-DEL comes from an MIT-licensed repository, ZINC22 follows the UCSF ZINC terms, and KinDEL is for non-commercial research and educational use only. Sources, attribution and the files each licence covers are listed in [`Background_Datasets/LICENSE.md`](Background_Datasets/LICENSE.md).

### Rebuilding a reference dataset from its original download

Every bundled dataset begins as a seeded sample of an original download, and `Background_Datasets/Downloaded/build_background_sets.py` is how that sample is produced. It draws **1500** molecules by default, which is why a `<stem>_1500.csv` sits beside each `<stem>_1000_*.csv` trio: the precompute stage below keeps the first 1000 that come through complete. The downloads themselves are not in the repository (see [Data provenance](#data-provenance)); place them in `Background_Datasets/Downloaded/` first. Run it from the repository root:

```bash
# all paths are relative to the repository root
python Background_Datasets/Downloaded/build_background_sets.py --input-dir "Background_Datasets/Downloaded"
python Background_Datasets/Downloaded/build_background_sets.py --input-dir "Background_Datasets/Downloaded" --dry-run
python Background_Datasets/Downloaded/build_background_sets.py --input-dir "Background_Datasets/Downloaded" --n 1500 --seed 42 --jobs 4
```

Two policies act on each molecule, and they are deliberately separate:

- **Standardisation policy** — `cartograph/config.py`, applied by `cartograph/standardise.py`. Salt stripping, metal disconnection, normalisation, neutralisation, isotope handling, element and valence checks, canonicalisation. The script calls `standardise(smiles, ANALYSIS)` and implements none of it, so a background molecule is prepared by exactly the same code as one a user pastes into the live tool.
- **Selection policy** — `SELECTION_POLICY_VERSION` and its constants at the top of `build_background_sets.py`. Only *which* standardised molecules are eligible to be sampled: a molecular-weight ceiling, a minimum heavy-atom count, and the PMI guards imported from `pmi_core`. It is not chemistry policy and cannot contradict `config.py`.

Two files are written beside each input, and one report per run in the input directory, where `<stem>` is the input filename and `<n>` the sample size:

| File | Contents |
|---|---|
| `<stem>_<n>.csv` | `smiles`, `name`, `original_smiles`, `transformations` |
| `<stem>_<n>.manifest.json` | Provenance: input SHA-256, RDKit and Python versions, both policy versions, the standardisation policy fingerprint, seed and sampling method, per-stage counts, rejection and transformation tallies, output SHA-256 |
| `build_background_sets_report.csv` | One row per input molecule, including rejected ones, with the reason |

Two runs over the same inputs are byte-identical apart from the manifest timestamp. If a dataset yields fewer than `n` eligible molecules the script writes every eligible row, warns, flags it in the manifest and exits non-zero — it never relaxes a filter to reach the target.

The manifests stay in `Downloaded/`; each `<stem>_<n>.csv` is then moved up to `Background_Datasets/`, which is where the shipped `<stem>_1500.csv` files sit and where the precompute stage below reads them.

> The source, licence and attribution of each shipped collection are recorded in [`Background_Datasets/LICENSE.md`](Background_Datasets/LICENSE.md).

### Precomputing the trio

`build_background_sets.py` produces a `<stem>_1500.csv` of standardised SMILES. `Background_Datasets/precompute_datasets.py` turns each one into the trio the app actually loads. `--data-dir` defaults to the directory the script is in, so it runs from any working directory:

```bash
python Background_Datasets/precompute_datasets.py                  # all three, every dataset
python Background_Datasets/precompute_datasets.py --only props umap    # skip the slow part
python Background_Datasets/precompute_datasets.py --only pmi --skip-existing   # resume a part-done run
python Background_Datasets/precompute_datasets.py --limit 20 --suffix _smoke   # quick end-to-end check
python Background_Datasets/precompute_datasets.py --umap-neighbours 15    # the published layout alone
python Background_Datasets/precompute_datasets.py --rename 1500=1000   # the default: how the shipped trios are named
python Background_Datasets/precompute_datasets.py --pmi-variants       # the three extra PMI methods, gated on the base file
```

`--target` (default 1000) is how many complete molecules each dataset ends up with, taken in input order; a molecule that fails any of the three stages is dropped from all of them, so the trio stays aligned row for row. `--rename` (default `1500=1000`) rewrites the output stem only — it is what turns `chembl_approved_drugs_1500.csv` into `chembl_approved_drugs_1000_pmi.csv`; input files are never renamed.

Outputs land beside the input in `Background_Datasets/`: `<stem>_pmi.csv`, `<stem>_props.csv` and `<stem>_umap.csv`, the `<stem>_umap_n{N}.csv` layout variants, plus a `<stem>_precompute.manifest.json`.

`--umap-neighbours` writes the alternative layouts the UMAP page's **Layout**
toggle offers. The default is all of 5, 15 and 30; `15`, the published setting,
keeps the plain `<stem>_umap.csv` name, and `--umap-neighbours 15` writes that
layout alone. Any other value is written as `<stem>_umap_n{N}.csv`, from the same molecules
and the same fingerprints, and is only loaded at startup if its `smiles` column
matches the base file row for row. Without these files the page still works —
the layouts that were not precomputed are shown disabled. The base `*_pmi.csv` is always
generated at 30 conformers, lowest energy (the published protocol). PMI is the slow part — roughly 9 minutes per 1000 molecules on 11 workers, against seconds for the other two.

`--pmi-variants` writes the other three PMI methods the PMI page's **Background set** row offers, from an existing `<stem>_pmi.csv`: `<stem>_pmi_c30_mean.csv`, `<stem>_pmi_c10_lowest.csv` and `<stem>_pmi_c10_mean.csv` (the `_mean` files add `NPR1_sd`, `NPR2_sd` and `n_conformers_averaged`), plus a `<stem>_pmi_variants.manifest.json`. It never re-selects molecules, and first recomputes the 30-conformer lowest-energy values and requires them to match the base file exactly, row for row — if they do not (a different RDKit build, say), nothing is written for that dataset and the script exits 2. The app only loads a variant whose `smiles` column matches the base file row for row.

Every value comes from the function the live routes call: `conformer_pmi()` for NPR1/NPR2, `calculate_properties()` for the ten descriptors, `calculate_molecular_fingerprint()` for the embedding input. The script reimplements none of it, so a background molecule is measured by exactly the same code as one a user submits. A molecule that fails keeps its row with blank values rather than being dropped, which is what keeps the three files aligned row for row.

> **`umap1`/`umap2` come from a fit on the background alone.** They are correct for the background-only view served by `/dataset_umap/{key}`. The joint route ignores them and refits background plus cycle molecules in a single `fit_transform`, because two independent embeddings do not share a coordinate space — overlaying stored background coordinates on joint-fit cycle points would look plausible and be wrong. UMAP output is also not stable across `umap-learn` versions even at `random_state=42`.

Each manifest records the input SHA-256, the RDKit / umap-learn / numpy / Python versions, `PMI_NUM_CONFS`, `PMI_SEED`, `FP_RADIUS`, `FP_BITS`, the `UMAP_PARAMS` actually used after the `n_neighbors` clamp, the standardisation policy version and fingerprint, and the per-status counts — so a trio can be checked against the protocol it claims to follow.

---

## Fragment & building-block libraries

Enumeration draws from three fragment sources, each a folder of validated `{name, smiles}` CSVs:

1. **Functional Groups (Small, ~150)** — nine classes of 150 fragments each, a compact set for quick exploration.
2. **Functional Groups (Large, 1000s)** — ten classes at greater depth, from 3,250 to 5,000 fragments each (about 48,000 in all).
3. **Building Blocks (By Reactivity)** — organised to mirror the reactions chemists actually run; the largest source, at about 180,000 fragments across 41 reaction-mode libraries of up to 5,000 each.

Before products are generated, each R-group's pool is sampled down to a cap that scales with the number of products requested, using that request's own random stream. The cap is chosen so the combinations across all R-groups number about `FRAG_POOL_MULTIPLIER` (5) times the target, and it never falls below `MAX_FRAGS_PER_RGROUP` (1000): a single R-group asked for 1000 products keeps up to 5000 fragments, while runs whose pools already give that many combinations keep 1000 per R-group as before. So a run always has enough building blocks to reach its target without stalling on duplicates, and picking a large library widens what *can* appear. A library no larger than the cap is used whole; a larger one is sampled, and the work a run does follows the product count, not the library size.

The building-block source is grouped by reactive class, and each class offers one or more **reaction modes** with a short description and, where relevant, drawing guidance. Classes include:

Aldehydes, Ketones, Alcohols, Phenols, Primary/Secondary Amines, Anilines, Thiols, Alkenes (Michael acceptor / unactivated / vinyl arene / all), Aryl & Heteroaryl Halides, Alkyl Halides, Boronic Acids/Esters, Terminal Alkynes, Carboxylic Acids, Amino Acids, Azides, Nitriles, and Sulfonyl Chlorides.

Reaction modes span, for example, reductive amination, nucleophilic addition, deoxygenative/deaminative/dethiolative/decarboxylative coupling, hydrogen-atom transfer, Suzuki/Sonogashira/Heck-type coupling, conjugate addition, click chemistry, and amide coupling. Modes that only make sense against a pre-drawn skeleton (e.g. click-to-triazole, sidechain attachments) carry inline guidance prompting you to draw the appropriate scaffold in Ketcher first.

**Licences.** The building-block and large functional-group libraries are derived from the Molport In-stock Building Block Database and are licensed under CC BY-NC 4.0 with attribution to Molport, so they may not be used commercially. The small functional-group libraries were written for Cartograph and are covered by the code's BSD 3-Clause licence. Fragments are named with internal `LAN-` identifiers; `Sorting_Building_Blocks/lan_id_map.csv` maps each one to the Molport ID of its parent building block. See [`Fragment_Libraries/LICENSE.md`](Fragment_Libraries/LICENSE.md).

Validated fragment libraries are cached to disk (`fragment_cache/`), keyed on a SHA-256 of each file's contents, so restarts with unchanged data are near-instant and editing a CSV invalidates its own entry automatically. See [Fragment cache](#fragment-cache) for what else is in the key.

### Building the carbonyl fragment library

`Sorting_Building_Blocks/carbonyl_fragment.py` turns a supplier catalogue into a
defunctionalisation library, cutting non-cyclic ketones, esters and amides at the
carbonyl. Run it from its own folder:

```bash
cd Sorting_Building_Blocks
python carbonyl_fragment.py                       # build the library
python carbonyl_fragment.py --dry-run             # report only, write no library
python carbonyl_fragment.py --limit 20000         # first N rows, for a smoke run
```

Two policies govern the result and they are kept apart on purpose:

- **Chemistry policy** — the element whitelist, salt stripping, metal handling,
  isotope stripping, neutralisation and the valence check. None of it is defined
  in the script; it lives in `cartograph/config.py` and is applied through
  `standardise()`, the same entry point PMI, UMAP and the descriptors use.
- **Selection policy** — which surviving fragments enter the library
  (`MAX_FRAGMENT_MW`, `MIN_FRAGMENT_HEAVY_ATOMS`, `ROUND_DOWN_TO`,
  `RANDOM_SEED`). This is script-local, versioned separately as
  `CARBONYL_SELECTION_POLICY_VERSION`, and deliberately shares no constant with
  `sort_building_blocks.py` — related policies, but a change to one must not
  move the other.

Filtering runs *before* fragmentation, so every fragment is derived from the
standardised molecule rather than the raw supplier string: a ketone supplied as
its hydrochloride gives the free base's fragment. The stored SMILES keeps its
`[*]` attachment point, while molecular weight and heavy-atom counts are
measured on the hydrogen-capped form.

Alongside the library the script writes `carbonyl_fragment_report.csv` — one row
per input row and per fragment, with its status (`kept`, `duplicate`, `trimmed`,
or a rejection code) — and `carbonyl_fragment.manifest.json`, recording the
input hash, both policy versions, the standardisation fingerprint, and every
rejection and warning count. Two runs over the same input are byte-identical
apart from the manifest timestamp.

---

## Data provenance

The repository holds every file the app loads at runtime, but not the raw
material those files were built from. The original reference-set downloads
(`Background_Datasets/Downloaded/*.csv`), the intermediate samples
(`Background_Datasets/Sampling/*.csv`), the MolPort building-block catalogue
and its per-class split (`Sorting_Building_Blocks/Building_Blocks/*.csv`), and
the pre-cap library originals (`Fragment_Libraries/*/_full_size_originals/`)
are not included in the repository.

The scripts that made every shipped file are in the repository, together with
their manifests, which record the input SHA-256, row counts, the RDKit and
Python versions, and the standardisation policy version and fingerprint. A
shipped file can therefore be traced to the exact input and code that produced
it, and rebuilt from the same input.

The MolPort building-block catalogue used to build the fragment libraries is
the Molport In-stock Building Block Database on Hugging Face,
[`molport/In-stock-Building-Block-Database`](https://huggingface.co/datasets/molport/In-stock-Building-Block-Database),
revision `8110f7f40f435881e95e197505a87677c413ba18` (12 May 2026; 1,053,679
compounds; CC BY-NC 4.0). To recreate the exact input file
`Sorting_Building_Blocks/molport_building_blocks.csv`:

1. Download that revision:
   `hf download molport/In-stock-Building-Block-Database --repo-type dataset --revision 8110f7f40f435881e95e197505a87677c413ba18 --local-dir molport_8110f7f`
2. Join the three tab-separated files in `data/` in filename order, keeping
   the header line (`SMILES`, `SMILES_CANONICAL`, `MOLPORTID`) once, change
   every tab to a comma, and write the result with CRLF line endings,
   including a final line ending.
3. The file's SHA-256 should be
   `91a960bf03389240f17b4da7a138dca77fe935ec4de98adb45437df8783c31a7`, the
   `input_sha256` recorded in
   `Sorting_Building_Blocks/Building_Blocks/sort_building_blocks.manifest.json`.
   The scripts in `Sorting_Building_Blocks/` then rebuild the libraries
   exactly.

Building-block fragments (in the building-block and large functional-group
libraries) are labelled `LAN-nnnnnn`: internal IDs, not supplier catalogue
numbers, assigned by `Sorting_Building_Blocks/assign_lan_ids.py` as the last
step of the building-block pipeline. The same script writes
`Sorting_Building_Blocks/lan_id_map.csv`, which maps each `LAN-` ID to the
Molport ID of its parent building block, so any fragment can be traced to
the compound it came from and that compound ordered.

---

## Reproducibility & methods

Cartograph fixes every stochastic step so results are repeatable and comparisons are fair:

- **Conformer protocol (PMI):** ETKDGv3 embedding, **30 conformers**, fixed seed **42**, MMFF minimisation with a UFF fallback for molecules MMFF cannot parameterise. In the published protocol NPR1/NPR2 are taken from the lowest-energy conformer, which is what the background `_pmi.csv` files hold. The app can also use 10 conformers and/or the unweighted mean NPR over the converged conformers (see *Analysis settings*); each background dataset ships a precomputed file for every method, built from the same molecules with the same code, so query molecules and background can always be compared on identical footing.
- **Enumeration sampling:** random by default, with fresh entropy each run — this is intentional sampling, not a reproducibility gap. Seeded mode is opt-in per run and gives each R position its own random stream derived from the seed and the R label.
- **Enantiomer canonicalisation:** NPR values derive from the inertia tensor, which is reflection-invariant, so enantiomers *should* map to the same point. Conformer sampling doesn't respect that symmetry on its own, so molecules are canonicalised to a single mirror-image representative first, enforcing it exactly.
- **Input canonicalisation:** SMILES are round-tripped to canonical form before hydrogen addition, so the same molecule embeds identically whether it came from Ketcher or a CSV.
- **UMAP:** fixed `random_state=42`, `n_neighbors=15`, `min_dist=0.1`, Jaccard metric, and a single joint `fit_transform` over cycle + background.
- **Safety guards:** molecules beyond heavy-atom / rotatable-bond ceilings are skipped rather than allowed to stall a worker, and are reported as failed products in the UI.

---

## Installation

**Requirements:** Conda or Miniconda. `environment.yml` installs Python 3.10, RDKit and every other dependency from conda-forge.

**Platforms:** Windows (x86-64), Linux (x86-64) and macOS (Apple Silicon) are supported; the conda dependencies in `environment.yml` have been solve-verified by dry run on all three, and the pip dependencies on all three, with macOS checked against macOS 12 or later: the scikit-learn versions `umap-learn` requires (1.6 and later) publish no Apple Silicon wheels for macOS 11.

```bash
# 1. Clone the repository
git clone https://github.com/ocorrigan/cartograph.git
cd cartograph

# 2. Create and activate the environment
conda env create -f environment.yml
conda activate cartograph
```

> RDKit is pinned to exactly `2025.09.6`. Conformer generation is only reproducible within a single RDKit build, so do not upgrade it inside this environment.

**Manual install (fallback).** If you cannot use the environment file, create the same environment by hand:

```bash
conda create -n cartograph -c conda-forge "python=3.10.*" pip "rdkit=2025.09.6" "librdkit=2025.09.6" "numpy=2.2.*" "pandas=2.3.*" "pillow=12.1.*" "reportlab=4.5.*" "cairo=1.18.*" -y
conda activate cartograph
pip install "fastapi~=0.136.1" "uvicorn~=0.52.4" "pydantic~=2.13.4" "python-multipart~=0.0.29" "cairosvg~=2.9.0" "umap-learn~=0.5.12"
```

---

## Running the app

### With Docker

The simplest way to run Cartograph locally, and the same image the hosted version uses. With [Docker Desktop](https://docs.docker.com/desktop/) installed, from the repository root:

```bash
docker build -t cartograph .
docker run --rm -p 127.0.0.1:7860:7860 -e CARTOGRAPH_PROFILE=full cartograph
```

Then open **http://localhost:7860**. `CARTOGRAPH_PROFILE=full` gives every PMI method and Most 3D Products; leave it out for the lighter `web` profile. Nothing is sent anywhere except your own machine. [DEPLOY.md](DEPLOY.md) covers the hosted deployment.

### With conda

```bash
uvicorn server:app --reload --port 8000
```

Then open **http://localhost:8000** — the root path redirects to the landing page. From there, choose the PMI, UMAP, or Properties tool.

To change the number of concurrent heavy (CPU-bound) workers to suit the host, set an environment variable before launching:

```bash
# Linux / macOS
CARTOGRAPH_WORKERS=6 uvicorn server:app --port 8000

# Windows PowerShell
$env:CARTOGRAPH_WORKERS=6; uvicorn server:app --port 8000
```

### Full and web profiles

`CARTOGRAPH_PROFILE` chooses what a running server offers. It is read once at
startup; an unknown value stops the server.

| | `full` (default when unset) | `web` |
|---|---|---|
| PMI methods | all four | `10 · lowest energy`, `10 · ensemble average` |
| Default method (live and background) | `30 · ensemble average` | `10 · ensemble average` |
| Most 3D Products | yes | no |
| Max PMI molecules (per run / per cycle / CSV rows) | 1000 | 200 |
| Heavy workers | `CARTOGRAPH_WORKERS` (default 6) | `CARTOGRAPH_WORKERS` (default 2), never more than 2 |

The server enforces the profile on every route; the pages read
`GET /app_config` and only offer what it allows.

```bash
# full — a local install (Windows PowerShell)
./run-full.ps1

# web — a hosted deployment (Linux), listens on $PORT (default 7860)
./run-web.sh
```

`run-full.ps1` is equivalent to `$env:CARTOGRAPH_PROFILE="full"; uvicorn server:app`,
and `run-web.sh` to `CARTOGRAPH_PROFILE=web CARTOGRAPH_WORKERS=2 uvicorn server:app --host 0.0.0.0 --port ${PORT:-7860}`.

---

## Project structure

```
cartograph/                              # (repository root)
├── server.py                            # FastAPI app: request models and route handlers
├── pmi_core.py                          # Conformer protocol and NPR calculation
├── cartograph/                          # Backend package: everything that is not a route
│   ├── config.py                        # Limits, policy versions and tunables
│   ├── standardise.py                   # The single molecule-standardisation pipeline
│   ├── concurrency.py                   # The bounded heavy-work executor
│   ├── streaming.py                     # NDJSON streaming helper over the executor
│   ├── shape.py                         # Standardised, cached PMI; spherical triangle
│   ├── embedding.py                     # Morgan fingerprints for UMAP and Tanimoto
│   ├── descriptors.py                   # The ten physicochemical descriptors
│   ├── enumeration.py                   # R-group coupling, sampling and validation
│   ├── fg_filters.py                    # Functional-group exclusion filters
│   ├── datasets.py                      # Background dataset discovery and loading
│   ├── fragments.py                     # Fragment sources and building-block metadata
│   ├── fragment_cache.py                # Content-addressed fragment validation cache
│   ├── rendering.py                     # Molecule depiction and SVG/PDF export
│   ├── errors.py                        # User-facing error messages
│   ├── security.py                      # Content-Security-Policy and response headers
│   ├── io_utils.py                      # Defensive CSV reading and body-size limits
│   └── data/                            # building_blocks.json, fg_filters.json
├── static/
│   ├── start.html                       # Landing page (redirected to from /)
│   ├── pmi.html                         # PMI Plot Tool
│   ├── umap.html                        # UMAP Plot Tool
│   ├── properties.html                  # Physicochemical Properties Tool
│   ├── *.js                             # Shared frontend modules (actions, cycles, CSV, export, ...)
│   ├── js/pages/                        # Each page's own script, one file per page
│   ├── css/                             # All stylesheets: shared modules and one per page
│   ├── vendor/                          # Vendored Plotly (plotly-2.35.2.min.js)
│   └── ketcher/                         # Vendored Ketcher structure editor
├── Background_Datasets/                 # {stem}_pmi/_props/_umap(_nN).csv, auto-discovered
│   ├── precompute_datasets.py           # Builds the trios from the {stem}_1500.csv inputs
│   ├── Downloaded/                      # build_background_sets.py and its sample manifests
│   ├── Sampling/                        # NCI Open and ZINC22 sampling scripts
│   └── LICENSE.md                       # Source and licence of each reference collection
├── Fragment_Libraries/
│   ├── functional_group_libraries_small/
│   ├── functional_group_libraries_big/
│   ├── building_block_libraries/        # By reactivity class
│   └── LICENSE.md                       # Licences of the fragment libraries
├── Sorting_Building_Blocks/             # Building-block classification and fragmentation
│   ├── Building_Blocks/                 # sort_building_blocks.manifest.json
│   ├── lan_id_map.csv                   # LAN- fragment ID -> Molport ID of the parent
│   └── LICENSE.md
├── licenses/                            # Full licence texts for bundled software
├── scripts/
│   └── benchmark_conformers.py          # 10 vs 30 conformer benchmark
├── deploy/                              # Hosted deployment: Caddyfile, caddy.Dockerfile, deploy.sh, env.example
├── Dockerfile                           # The app image, for hosting and local use
├── compose.yaml                         # App + Caddy for the hosted deployment (see DEPLOY.md)
├── run-full.ps1                         # Launcher, full profile (Windows)
├── run-web.sh                           # Launcher, web profile (Linux)
├── environment.yml                      # Portable conda environment
├── CITATION.cff                         # How to cite the software
├── DEPLOY.md
├── LICENSE                              # BSD 3-Clause, for the code
├── THIRD_PARTY_NOTICES.md               # Ketcher and Plotly licences
└── README.md
```

> The frontend is deliberately plain HTML/JS with Plotly and Ketcher both vendored locally — there is no build step, and the app runs without internet access.

---

## API reference

All endpoints are served by `server.py`. Long-running endpoints stream **NDJSON** and honour client disconnects (closing the tab or pressing Cancel stops the work server-side).

**Core / datasets**

| Method | Path | Purpose |
|---|---|---|
| `GET` | `/` | Redirect to the landing page |
| `GET` | `/app_config` | The deployment profile: offered PMI methods, defaults, features, enumeration ceilings |
| `GET` | `/datasets` | List available PMI reference datasets, with the PMI methods each has precomputed |
| `GET` | `/dataset/{key}` | NPR1/NPR2 + SMILES for a dataset; `?pmi_method=` picks the background set |
| `GET` | `/dataset_umap/{key}` | Pre-computed UMAP coordinates for a dataset |
| `GET` | `/dataset_props/{key}` | Pre-computed properties for a dataset |
| `GET` | `/top5_triangle/{key}` | Top-5 % spherical-region vertices |
| `GET` | `/top10_triangle/{key}` | Top-10 % spherical-region vertices |

**Shape / PMI**

| Method | Path | Purpose |
|---|---|---|
| `POST` | `/calculate_pmi` | NPR1/NPR2 for one molecule (`num_confs` and `aggregate` pick the method) |
| `POST` | `/calculate_bulk_pmi_stream` | NPR1/NPR2 for a list (at most `MAX_PMI_PRODUCTS`: 1000 `full`, 200 `web`), streamed with progress + cancel |
| `POST` | `/enumerate` | Streaming R-group enumeration + PMI scoring |
| `POST` | `/enumerate_shape` | "Most 3D Products" — exhaustive single-R-group shape ranking (`full` profile only) |

**Chemical space / UMAP**

| Method | Path | Purpose |
|---|---|---|
| `POST` | `/calculate_joint_umap` | Joint embedding of cycle + background |
| `POST` | `/calculate_cycle_only_umap` | Cycle-only embedding |
| `POST` | `/enumerate_umap` | Streaming R-group enumeration, structures only; the page embeds them on Recalculate UMAP |
| `POST` | `/tanimoto_to_anchor` | Tanimoto similarity of a list to one anchor |

**Properties**

| Method | Path | Purpose |
|---|---|---|
| `POST` | `/calculate_bulk_props` | Ten descriptors for a list |
| `POST` | `/enumerate_props` | Streaming R-group enumeration + property profiling; optional `property_ranges` discards out-of-range products (frames then carry `out_of_range`) |

**Fragment libraries**

| Method | Path | Purpose |
|---|---|---|
| `GET` | `/fragment_sources` | List fragment sources |
| `GET` | `/fragment_libraries/{source_key}` | Libraries in a source (grouped for building blocks) |
| `GET` | `/fragments/{source_key}/{library_key}` | Fragments in a library |
| `GET` | `/fg_filters` | The functional-group exclusion catalogue and its version |
| `POST` | `/fragment_counts` | How many fragments a library selection holds, and how many survive its exclusions |

**Rendering / export**

| Method | Path | Purpose |
|---|---|---|
| `GET` | `/mol_image` | SVG depiction of a SMILES (sizeable, stereo-annotated) |
| `POST` | `/svg_to_pdf` | Convert a plot SVG to PDF |
| `POST` | `/combine_svgs` | Tile many SVGs into a combined PNG or PDF |

`GET /heavy_stats` reports the executor's live counters; see
[Concurrency & the execution service](#concurrency--the-execution-service).

---

## Configuration & resource limits

Key constants live in `cartograph/config.py` and are documented inline. They bound how much work any single request can ask for, protecting the host from oversized or malicious input:

- **Enumeration:** `MAX_PRODUCTS` (product ceiling), `MAX_PMI_PRODUCTS` (tighter ceiling for PMI-page enumeration), `MAX_FRAGS_PER_RGROUP` (floor on the per-R-group fragment pool cap), `FRAG_POOL_MULTIPLIER` (the pool cap is sized so the R-groups' combinations number about this many times the requested product count), `ATTEMPT_MULTIPLIER`, `STALL_LIMIT`, `ENUM_SEED` (`None`, deliberately — see [Reproducibility & methods](#reproducibility--methods)).
- **Shape enumeration:** `MAX_SHAPE_PRODUCTS` (exhaustive-pool ceiling) and `SHAPE_WARN_PRODUCTS` (UI warns above this).
- **PMI guards:** `PMI_NUM_CONFS`, `PMI_SEED`, `MAX_PMI_HEAVY_ATOMS`, `MAX_PMI_ROT_BONDS`, and the two iteration limits `PMI_EMBED_MAX_ITERATIONS` and `PMI_MINIMISE_MAX_ITERS` — all in `pmi_core.py`. `PMI_METHODS` (in `config.py`) lists the four PMI methods; the deployment profile decides which of them are offered and which is the default.
- **UMAP:** `MAX_UMAP_POINTS`, `MIN_UMAP_POINTS`, `UMAP_PARAMS`, `UMAP_NEIGHBOUR_OPTIONS`, `FP_RADIUS`, `FP_BITS`, `FP_INCLUDE_CHIRALITY`.
- **Input / rendering:** `MAX_SMILES_LEN`, `MAX_LIST_SMILES_LEN` (per entry inside a bulk list), `MAX_CYCLE_MOLECULES` (1000 molecules per bulk or UMAP request), image dimension bounds (`MIN_IMG_DIM`, `MAX_IMG_DIM`).
- **CSV uploads:** `MAX_CSV_ROWS` (1000, UMAP and Properties) and `MAX_CSV_ROWS_PMI` (PMI, equal to the profile's `MAX_PMI_PRODUCTS`: 1000 `full`, 200 `web`). These are enforced in the browser, which truncates a longer file to its first rows with a warning; `static/csv-values.js` mirrors both values (the `web` value for PMI, which the PMI page replaces with the server's cap from `/app_config`).
- **Policy versions:** `STANDARDISATION_POLICY_VERSION`, `VALIDATION_POLICY_VERSION`, `CACHE_SCHEMA_VERSION`.

A `DEBUG` flag (default `False`) enables verbose per-request diagnostics on the server console.

### Concurrency & the execution service

Every CPU-bound operation — RDKit conformer generation, depiction and coupling, UMAP fitting, property calculation, CairoSVG rasterisation, Pillow compositing — runs through a bounded executor. Nothing calls RDKit on the event loop, and nothing reaches it outside a pool. There are two pools. The **heavy** pool runs all of that work except one thing: the 2D structure images served by `/mol_image`, which run on a separate **light** pool. A drawing takes milliseconds, so keeping it apart means a gallery of structure images never queues behind conformer generation, and a burst of images never fills the heavy queue and turns a PMI run away with a 503. Only depiction runs on the light pool; anything slower belongs on the heavy one.

| Variable | Default | Meaning |
| --- | --- | --- |
| `CARTOGRAPH_WORKERS` | 6 (`full`), 2 (`web`, which never uses more than 2) | Heavy jobs that may execute at once. The hard CPU ceiling. |
| `CARTOGRAPH_MAX_QUEUE` | `WORKERS × 16` | Callers that may wait for a worker. Past this, requests are shed. |
| `CARTOGRAPH_MAX_STREAMS` | 8 (`full`), 3 (`web`) | Heavy streaming runs (`/enumerate`, `/enumerate_shape`, `/enumerate_props`, `/calculate_bulk_pmi_stream`) open at once. A run past this is refused with 503 before it starts; an admitted run's jobs skip the queue cap. |
| `CARTOGRAPH_HEAVY_TIMEOUT` | 120 s | Wall-clock ceiling on one unit of heavy work. |
| `CARTOGRAPH_PMI_CACHE_SIZE` | 50000 | Entries in the in-memory PMI result cache; 0 disables it. |
| `CARTOGRAPH_LIGHT_WORKERS` | 2 | Light-pool workers: `/mol_image` depictions drawn at once. |
| `CARTOGRAPH_LIGHT_MAX_QUEUE` | 256 | Depictions that may wait for a light worker; deep because each job is a single drawing. Past this, requests are shed. |
| `CARTOGRAPH_LIGHT_TIMEOUT` | 15 s | Wall-clock ceiling on one depiction. |

The default of 6 assumes at least 6 physical CPU cores. On a smaller host, set `CARTOGRAPH_WORKERS` to the number of physical cores; setting it higher only queues work.

The PMI cache is per process, is lost on restart, and is keyed on the standardised SMILES together with the conformer protocol (conformer count, seed, iteration limits) and the RDKit version — so a protocol change or a library upgrade can never return a stale coordinate. `GET /heavy_stats` reports its `hits`, `misses` and `size`.

`GET /heavy_stats` reports live `active`, `queued`, high-water marks and `completed` / `rejected` / `timed_out` counts — useful when sizing `CARTOGRAPH_WORKERS` for a host. The same counters for the light pool are under its `light` key.

**Overload responses.** A full queue answers **503** with `Retry-After: 5` and a JSON body giving `queued`, `queue_limit` and `workers`. A job past its deadline answers **504** with `timeout_seconds`. Streaming endpoints have already sent their status line by the time work starts, so they emit a terminal NDJSON frame instead — `{"type": "error", "reason": "overloaded" | "timeout", "error": "..."}`.

**What cancellation can and cannot do.** A job still waiting for a worker is genuinely cancelled when its caller disconnects. A job already inside RDKit or CairoSVG is not: CPython cannot interrupt a running C++ call, and there is no portable mechanism for it. A timeout or disconnect therefore releases the *caller* — the worker finishes its current item and only then frees its slot. Two consequences follow, both deliberate:

- The slot is held until the underlying future completes, never released when the caller gives up. Releasing early would let a replacement start while the abandoned job still held a pool thread, and the worker ceiling would be breached.
- Because a runaway call cannot be stopped, the input guards matter: `MAX_PMI_HEAVY_ATOMS` / `MAX_PMI_ROT_BONDS` keep conformer generation bounded, and the export limits above bound rasterisation. Enumeration endpoints check for client disconnection *between* batches, which is the finest granularity available.

> ### Public hosting requires more than this
>
> The executor bounds work **inside one process**. It is not a substitute for the two things a public deployment needs:
>
> **1. Process-level rate limiting.** Nothing here limits how many requests a single client may issue. One client can fill the queue and every other user gets 503s — the server stays up, but it is trivially deniable. Put a reverse proxy in front (nginx `limit_req`, Caddy `rate_limit`, or an API gateway) with a per-IP limit, and keep the connection and body-size limits there too.
>
> **2. A real job queue for anything long-running.** Exhaustive shape enumeration and large UMAP fits run for minutes. Holding an HTTP connection open for that does not survive contact with load balancers, proxy timeouts or a deploy. For multi-user hosting, move that work to a task queue (Celery, RQ, Dramatiq, or a cloud queue) with a job-id/poll or websocket protocol, and keep the synchronous endpoints for interactive-latency work only.
>
> Also note that `CARTOGRAPH_WORKERS` is **per process**. Running under `uvicorn --workers N` or several containers multiplies the true CPU ceiling by N; size it against cores per process, not cores per host. The app itself has no authentication and no per-client limits. The hosted instance runs it behind Caddy, which adds HTTPS, per-address rate limits and a request-size limit, and keeps long-running work bounded by serving the `web` profile (10-conformer PMI methods, no Most 3D Products) rather than through a job queue. See [DEPLOY.md](DEPLOY.md).

### Export limits

`/svg_to_pdf` and `/combine_svgs` accept SVG from the client and turn it into raster or PDF output, which makes them the most memory-hungry endpoints in the app. A few hundred bytes of SVG can declare a canvas of billions of pixels, and rasterising it allocates four bytes each — so every limit below is enforced **before** any pixels are produced, and every size refusal answers **HTTP 413** with a JSON `{"error": ...}` body.

| Constant | Default | Bounds |
| --- | --- | --- |
| `MAX_SVG_REQUEST_BYTES` | 16 MB | Whole request body, refused before JSON or form parsing |
| `MAX_SVG_BYTES` | 2 MB | One SVG document |
| `MAX_TOTAL_SVG_BYTES` | 12 MB | All SVGs in one combine request |
| `MAX_COMBINE_SVGS` | 100 | Number of SVGs per combine request |
| `MAX_SVG_DIM` | 5 000 px | Longest edge of a single image, as the SVG declares it |
| `MAX_SVG_PIXELS` | 25 M | Area of one rasterised tile |
| `MAX_COMBINED_PIXELS` | 100 M | Area of the assembled grid |
| `COMBINE_SCALE` | 3 | Supersampling factor applied to each tile |

**Sizing these for a host.** Peak memory for a combine request is roughly the combined canvas plus one tile, since tiles are rendered, pasted and closed one at a time. At 4 bytes per pixel, `MAX_COMBINED_PIXELS` of 100 M is about **400 MB** for the canvas, plus up to 100 MB for the largest tile (`MAX_SVG_PIXELS` × 4). Budget ~600 MB of headroom per concurrent export, and remember `CARTOGRAPH_WORKERS` governs how many heavy requests run at once. On a small VM (1–2 GB), drop `MAX_COMBINED_PIXELS` to 25 M and `MAX_SVG_PIXELS` to 8 M.

Note that `COMBINE_SCALE` multiplies each tile's area by 9, so raising it from 3 to 4 nearly doubles memory for the same input.

Two limits are easy to get wrong when tuning:

- **Byte limits are bytes, not characters.** They are measured on the UTF-8 encoding. `len()` on a Python `str` counts code points, so a 3-million-character document of astral-plane characters is 12 MB — four times what a character-based check would think.
- **An SVG with no `width`/`height` and no `viewBox` is rejected**, not rendered at some default. Such a document has no intrinsic size, so there is nothing to check a limit against. Percentage dimensions are treated the same way and resolved from the `viewBox` instead, since a percentage is relative to a viewport the document does not have.

Requests that are merely malformed — a broken `viewBox`, a non-SVG payload, invalid JSON — answer **400**, so a client can tell "you sent too much" from "you sent something I could not read".

### Fragment cache

`fragment_cache/` holds the validated `{name, smiles}` rows for each fragment CSV. It is **disposable generated state**: deleting it is always safe, and the next start rebuilds it. That rebuild is not free: validating the ~230,000 shipped fragments from scratch takes about a minute (54 s on 2 cores under Linux), against a few seconds to read the cache. The Docker image builds the cache during the build, so containers start warm. Deleting it is safe, but do not do it casually on a machine you are about to demo from.

Each entry is keyed on a **SHA-256 of the source file's bytes**, combined with `CACHE_SCHEMA_VERSION`, `VALIDATION_POLICY_VERSION` and the RDKit version. Any difference in any of those misses the cache, so:

- Editing a CSV invalidates its entry even if the edit keeps the file exactly the same length and lands in the same second. A key of file size and modification time would miss such an edit.
- Upgrading RDKit invalidates every entry, because an RDKit upgrade can change which SMILES parse — which is precisely what the cache records.
- Changing the validation rule invalidates every entry by bumping `VALIDATION_POLICY_VERSION`; nobody has to remember to clear the directory.

Writes go to a temp file and are moved into place with `os.replace`, so an interrupted start cannot leave a half-written entry. An entry that is unreadable is deleted rather than left to fail on every subsequent start, and an entry whose content would be unchanged is not rewritten at all.

**It is not in source control.** A cache built on another machine, under another RDKit, is not portable, and ~17 MB of generated JSON in git is a stale-data hazard rather than an asset. If you want a warm cache in a release image — the only reason to distribute one — build it during the image build rather than committing it:

```dockerfile
# after copying the library CSVs and installing the environment
RUN python -c "import server"      # populates fragment_cache/ for this RDKit
```

That keeps the cache pinned to the exact RDKit in the image, which a committed cache cannot be.

---

## Troubleshooting

- **A dataset doesn't appear.** Confirm all three CSVs (`_pmi`, `_props`, `_umap`) share the same stem and sit in `Background_Datasets/`, then restart. Each page lists a dataset only if its own file is there (`_pmi` for PMI, `_umap` for UMAP, `_props` for Properties), so a missing file hides the dataset on that page alone; an unreadable one is skipped with a console warning rather than crashing startup.
- **Edited building blocks aren't reflected.** This should not happen: the cache is keyed on a SHA-256 of each CSV's contents, so any edit misses it and the file is re-parsed on the next start. If it does, delete `fragment_cache/` — that is always safe — and report it.
- **Enumeration returns zero products with no obvious reason.** Every attachment point drawn on the scaffold must have a fragment library assigned, and each attachment point may only be configured once — the API returns a clear error for unassigned or duplicated positions.
- **The colour picker freezes in Microsoft Edge.** This is a known Chromium regression in the EyeDropper API, not a Cartograph bug. Workaround: disable hardware acceleration at `edge://settings/system`.

---

## Tech stack

**Backend:** FastAPI · RDKit · umap-learn · uvicorn · Pydantic v2 · pandas · NumPy · cairosvg · Pillow · reportlab
**Frontend:** plain HTML/JS · Plotly 2.35.2 (vendored locally) · Ketcher (vendored locally)

---

## Live demo

A hosted instance is available at <https://cartograph-chem.duckdns.org/>.

## Data handling

Structures entered on the hosted instance are sent to the server to be calculated, and the results are returned to the browser. Nothing a visitor enters is written to disk or a database, and there are no cookies, analytics or third-party requests. Calculated PMI values are cached in memory until the server restarts. Caddy keeps a 14-day access log of requested paths with timestamps and truncated IP addresses, with SMILES removed from query strings; a structure that fails to process may have its first 60 characters written to the error log. For confidential structures, run Cartograph locally with Docker (see [Running the app](#running-the-app)).

## Citing Cartograph

If you use Cartograph in your work, please cite the preprint:

> Corrigan, O. J.; Allinson, S. L.; Docherty, J. H. Cartograph: From Scaffold to
> Chemical Space. *ChemRxiv* **2026**.
> DOI: [10.26434/chemrxiv.15014540/v1](https://doi.org/10.26434/chemrxiv.15014540/v1).
> This content is a preprint and has not been peer-reviewed.

```bibtex
@article{corrigan2026cartograph,
  title   = {Cartograph: From Scaffold to Chemical Space},
  author  = {Corrigan, Oliver J. and Allinson, Sarah L. and Docherty, Jamie H.},
  journal = {ChemRxiv},
  year    = {2026},
  doi     = {10.26434/chemrxiv.15014540/v1},
  note    = {Preprint},
}
```

## Licence

The Cartograph source code is released under the BSD 3-Clause Licence. See
[`LICENSE`](LICENSE) for details.

The data shipped with Cartograph are not covered by that licence and keep the
terms of their sources:

| Data | Licence | Details |
|---|---|---|
| Building-block and large functional-group libraries, `lan_id_map.csv` | CC BY-NC 4.0, attribution to Molport | [`Fragment_Libraries/LICENSE.md`](Fragment_Libraries/LICENSE.md) |
| Small functional-group libraries | BSD 3-Clause, as for the code | [`Fragment_Libraries/LICENSE.md`](Fragment_Libraries/LICENSE.md) |
| ChEMBL Approved Drugs and Natural Products | CC BY-SA 3.0 | [`Background_Datasets/LICENSE.md`](Background_Datasets/LICENSE.md) |
| GDB-13 | CC BY 4.0 | as above |
| NCI Open | Public domain | as above |
| DOS-DEL | MIT (coleygroup/del_qsar) | as above |
| ZINC22 | UCSF ZINC terms | as above |
| KinDEL | KinDEL licence, non-commercial research and education only | as above |

Because the Molport-derived libraries and KinDEL are non-commercial, a copy of
Cartograph offered commercially must leave them out or obtain permission from
their owners. The code itself carries no such restriction.

The bundled Ketcher editor (`static/ketcher/`, Apache License 2.0) and Plotly
(`static/vendor/plotly-2.35.2.min.js`, MIT) keep their own licences; see
[`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md), with the full licence texts
in [`licenses/`](licenses/).