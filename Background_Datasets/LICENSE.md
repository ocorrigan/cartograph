# Licences for the reference collections

The Cartograph source code is released under the BSD 3-Clause licence (see
`LICENSE` in the repository root). **That licence does not cover the data in
this folder.** Each reference collection is derived from a third-party source
and remains under that source's terms, listed below.

For every collection, the files covered are:

- `{stem}_1500.csv`, the standardised sample built by
  `Downloaded/build_background_sets.py`;
- `{stem}_1000_pmi.csv`, `{stem}_1000_pmi_c30_mean.csv`,
  `{stem}_1000_pmi_c10_lowest.csv`, `{stem}_1000_pmi_c10_mean.csv`,
  `{stem}_1000_props.csv`, `{stem}_1000_umap.csv`, `{stem}_1000_umap_n5.csv`
  and `{stem}_1000_umap_n30.csv`, the values calculated from that sample by
  `precompute_datasets.py`;
- the manifests beside them.

**Changes made to every source.** Structures were standardised (salts
stripped, charges neutralised, isotope labels removed; policy version 1),
filtered for size, flexibility and elements, de-duplicated and sampled at
random with seed 42. Shape, property and UMAP values were then calculated by
Cartograph. The source files were obtained before 8 September 2026, and the
SHA-256 of each is recorded in `Downloaded/{stem}_1500.manifest.json`.

| Collection | Stem | Source | Licence or terms |
|---|---|---|---|
| ChEMBL Approved Drugs | `chembl_approved_drugs` | ChEMBL, EMBL-EBI, approved small-molecule drugs (max_phase = 4), <https://www.ebi.ac.uk/chembl/> | [CC BY-SA 3.0 Unported](https://creativecommons.org/licenses/by-sa/3.0/) |
| ChEMBL Natural Products | `chembl_natural_products` | ChEMBL, EMBL-EBI, compounds flagged as natural products | [CC BY-SA 3.0 Unported](https://creativecommons.org/licenses/by-sa/3.0/) |
| ZINC22 | `zinc22` | 5,000 random substances from ZINC-22 via CartBlanche22, UCSF, <https://cartblanche22.docking.org/> | [UCSF ZINC terms](https://wiki.docking.org/index.php/UCSF_ZINC_License): free to use; major portions may not be redistributed without the written permission of John Irwin |
| Generated Database, GDB-13 | `gdb13` | GDB-13 random sample of 1 million (`gdb13.1M.freq.ll.smi.gz`), Reymond group, University of Bern, Zenodo record [10.5281/zenodo.5172018](https://doi.org/10.5281/zenodo.5172018) | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) (Zenodo record). The GDB terms also state that GDB may not be used in patents |
| NCI Open | `nci_open` | NCI Open Database, release of May 2012 (`NCI-Open_2012-05-01.sdf.gz`), Developmental Therapeutics Program, National Cancer Institute | Public domain |
| DOS-DEL | `dos_del` | DD1S library (`DD1S_CAIX_QSAR.csv`) from the [coleygroup/del_qsar](https://github.com/coleygroup/del_qsar) repository; the DNA attachment point is capped as a methyl amide | MIT licence, Copyright (c) 2021 coleygroup (full notice below) |
| KinDEL (DDR1, MAPK14) | `kindel` | KinDEL training data, insitro, <https://github.com/insitro/kindel> | [KinDEL licence](https://github.com/insitro/kindel/blob/main/LICENSE.md) (Insitro Inc.): non-commercial research and educational use only; incorporates the [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/) terms |

## What this means in practice

- **ChEMBL files** are distributed under CC BY-SA 3.0. If you share or adapt
  them, keep the attribution and release your version under the same licence.
- **KinDEL files** may be used for non-commercial research and education only.
  Commercial use needs a separate licence from Insitro Inc.
- **ZINC22, GDB-13, NCI Open and DOS-DEL files** may be reused with the
  attribution below. The ZINC22 and GDB-13 files are small samples of those
  databases; do not use them to redistribute major portions of either.
- If you build a Cartograph image or copy that is offered commercially, use
  only the collections whose terms allow it, or obtain permission.

## Attribution and citations

- **ChEMBL**: B. Zdrazil *et al.*, The ChEMBL Database in 2023: a drug
  discovery platform spanning multiple bioactivity data types and time
  periods, *Nucleic Acids Res.*, 2024, **52**, D1180–D1192,
  doi:10.1093/nar/gkad1004.
- **ZINC22**: B. I. Tingle *et al.*, ZINC-22 — A Free Multi-Billion-Scale
  Database of Tangible Compounds for Ligand Discovery, *J. Chem. Inf. Model.*,
  2023, **63**, 1166–1176, doi:10.1021/acs.jcim.2c01253.
- **GDB-13**: L. C. Blum and J.-L. Reymond, 970 Million Druglike Small
  Molecules for Virtual Screening in the Chemical Universe Database GDB-13,
  *J. Am. Chem. Soc.*, 2009, **131**, 8732–8733, doi:10.1021/ja902302h; data
  from T. Fink, L. C. Blum, L. Ruddigkeit, R. van Deursen and J.-L. Reymond,
  GDB Databases, Zenodo, 2021, doi:10.5281/zenodo.5172018.
- **NCI Open**: we thank the National Cancer Institute (NCI), Division of
  Cancer Treatment and Diagnosis (DCTD), Developmental Therapeutics Program
  (DTP), <https://dtp.cancer.gov>, for making these structures available.
- **DOS-DEL**: C. J. Gerry, M. J. Wawer, P. A. Clemons and S. L. Schreiber,
  DNA Barcoding a Complete Matrix of Stereoisomeric Small Molecules,
  *J. Am. Chem. Soc.*, 2019, **141**, 10225–10235, doi:10.1021/jacs.9b03051;
  data via K. S. Lim *et al.*, *J. Chem. Inf. Model.*, 2022, **62**,
  2316–2331, doi:10.1021/acs.jcim.2c00041.
- **KinDEL**: B. Chen *et al.*, KinDEL: DNA-Encoded Library Dataset for
  Kinase Inhibitors, arXiv:2410.08938.

## MIT licence notice for the DOS-DEL source data

The DOS-DEL files are derived from data in the coleygroup/del_qsar
repository, which carries the following notice.

```
MIT License

Copyright (c) 2021 coleygroup

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```
