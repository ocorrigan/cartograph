# Licences for the fragment libraries

The Cartograph source code is released under the BSD 3-Clause licence (see
`LICENSE` in the repository root). The fragment libraries in this folder are
data, and two of the three folders carry a different licence.

| Folder | Source | Licence |
|---|---|---|
| `building_block_libraries/` | Derived from the Molport In-stock Building Block Database | [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) |
| `functional_group_libraries_big/` | Derived from the Molport In-stock Building Block Database | [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) |
| `functional_group_libraries_small/` | Written for Cartograph by its authors | BSD 3-Clause, as for the code |

## Molport-derived libraries

**Source.** Molport In-stock Building Block Database, published by Molport on
Hugging Face as
[`molport/In-stock-Building-Block-Database`](https://huggingface.co/datasets/molport/In-stock-Building-Block-Database),
revision `8110f7f40f435881e95e197505a87677c413ba18` (12 May 2026; 1,053,679
compounds), licensed under CC BY-NC 4.0. Data © Molport.

**Changes made.** The building blocks were sorted by reactive group, and each
was converted into the fragment that a chosen reaction would attach: the
leaving group was removed and an attachment point `[*]` placed at the atom
that forms the new bond. Structures were standardised, de-duplicated and
sampled down to at most 5,000 fragments per library with seed 42. Each
fragment is named with an internal Cartograph identifier, `LAN-` followed by
six digits; these are not Molport catalogue numbers. The scripts that made
the libraries are in `Sorting_Building_Blocks/`.

**Terms.** These files may be shared and adapted for non-commercial purposes,
with attribution to Molport and an indication of any changes. They may not be
used commercially. If you build a Cartograph copy or image that is offered
commercially, leave these two folders out or obtain permission from Molport.

**Tracing a fragment to its building block.**
`Sorting_Building_Blocks/lan_id_map.csv` maps each `LAN-` identifier to the
Molport ID of the building block it came from, so the parent compound can be
looked up and ordered. That file is covered by the same CC BY-NC 4.0 licence.

## Small functional-group libraries

The nine libraries in `functional_group_libraries_small/` (150 fragments
each) were written for Cartograph with the help of a large language model and
checked by the authors. They contain no supplier data and are released under
the repository's BSD 3-Clause licence.
