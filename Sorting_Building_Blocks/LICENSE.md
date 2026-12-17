# Licences in this folder

The scripts in this folder are part of the Cartograph source code and are
released under the BSD 3-Clause licence (see `LICENSE` in the repository
root).

`lan_id_map.csv` maps each Cartograph `LAN-` fragment identifier to the
Molport ID of its parent building block. It is derived from the Molport
In-stock Building Block Database (Hugging Face revision
`8110f7f40f435881e95e197505a87677c413ba18`, 12 May 2026) and is licensed
under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/), with
attribution to Molport. See `Fragment_Libraries/LICENSE.md` for the full
terms.

The Molport catalogue itself (`molport_building_blocks.csv`) and the
per-class split in `Building_Blocks/` are not included in the repository. To
rebuild them, see "Data provenance" in the README.
