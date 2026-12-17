"""
pmi_core.py — the conformer protocol, shared by the server and every
precomputation script.

This module imports RDKit and nothing else, so the precomputation scripts can
import it without pulling in fastapi, umap or cairosvg, and the live server
and the background datasets share one implementation rather than two copies.

What the protocol does
----------------------
Embed `num_confs` conformers with a fixed seed, minimise them with MMFF94
(falling back to UFF for molecules MMFF cannot parameterise), and report the
descriptors of the lowest-energy conformer. Deterministic for a given
(smiles, num_confs, seed), and identical for a pair of enantiomers.

Convergence policy
------------------
RDKit's MMFFOptimizeMoleculeConfs and UFFOptimizeMoleculeConfs return one
`(not_converged, energy)` pair per conformer, where the first element is 0 if
the minimisation converged and 1 if it stopped at the iteration limit. The
implementation this replaces discarded that flag — `for cid, (_, e) in
zip(cids, res)` — and sorted every energy together. That is not a rounding
issue: a conformer stopped early sits partway down its energy well, so its
energy is an arbitrary upper bound rather than a minimum, and the numbers are
not comparable. Measured on an octadecane ensemble, the same conformers score
−1.36 kcal/mol converged and +27.3 stopped at one iteration.

The policy is therefore explicit:

1. If any conformer converged, the lowest-energy **converged** conformer is
   selected. Non-converged conformers never win the comparison, whatever
   their reported energy.
2. If the ensemble minimised but nothing converged, the lowest-energy
   conformer is still returned — geometry from a partial minimisation is
   usually serviceable — but the result is labelled `not_converged` and
   carries `converged_confs = 0` so a caller can filter it out. Set
   ACCEPT_UNCONVERGED = False to reject these instead.
3. If neither force field can parameterise the molecule, the result is a
   **failure**. The previous code fell back to `energies = [(0.0, cid) for cid
   in cids]`, giving every conformer a fabricated energy of zero and then
   reporting the first one as the lowest-energy result. An unminimised
   embedding is never labelled a minimum here.

Ensemble average
----------------
Alongside the lowest-energy conformer, every result that produces
coordinates also carries the mean and population standard deviation of
NPR1/NPR2 over the conformers the convergence policy allows: the converged
conformers if any converged, otherwise (when unconverged results are
accepted) every minimised conformer. `mean_over` is that count. Nothing else
about the protocol changes; the lowest-energy values are computed exactly as
before, and `calculate_pmi` still returns them unless asked for "mean".
"""

import statistics
from dataclasses import dataclass, field, asdict
from typing import Optional

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors3D, rdMolDescriptors
from rdkit.Chem.rdchem import ChiralType

# ── Protocol constants ───────────────────────────────────────────────
PMI_NUM_CONFS = 30       # conformers per molecule
PMI_SEED      = 42       # fixed seed -> reproducible NPR coordinates

# Worst-case guards: a very large, very floppy molecule can make conformer
# embedding run for a long time and pin a worker (the underlying C++ call
# cannot be interrupted portably). Anything past these bounds is refused.
MAX_PMI_HEAVY_ATOMS = 80
MAX_PMI_ROT_BONDS   = 20

# Iteration limits, both configurable and both actually applied. The
# minimisation limit is stated explicitly rather than left at RDKit's default
# of 200, so convergence can be checked against a known bound.
PMI_EMBED_MAX_ITERATIONS = 400
PMI_MINIMISE_MAX_ITERS   = 500

# Whether an ensemble in which nothing converged still yields coordinates.
# See "Convergence policy" above.
ACCEPT_UNCONVERGED = True

# How a conformer ensemble is reduced to one NPR point. "lowest" is the
# published protocol and the default everywhere in this module; "mean" is the
# unweighted ensemble average described in conformer_pmi().
PMI_AGGREGATES = ("lowest", "mean")

# PmiResult fields added with the ensemble average. as_dict() emits them after
# every pre-existing key, so the dict a caller already relied on keeps its
# keys, values and order.
_ENSEMBLE_FIELDS = ("npr1_mean", "npr2_mean", "npr1_sd", "npr2_sd", "mean_over")


def _check_aggregate(aggregate):
    if aggregate not in PMI_AGGREGATES:
        raise ValueError(f"aggregate must be one of {list(PMI_AGGREGATES)}, "
                         f"not {aggregate!r}")


class PmiStatus:
    """Why a calculation ended the way it did."""
    OK              = "ok"               # converged conformer selected
    NOT_CONVERGED   = "not_converged"    # minimised, nothing converged
    UNPARSEABLE     = "unparseable"      # RDKit could not read the SMILES
    TOO_LARGE       = "too_large"        # past the heavy-atom / rot-bond guard
    EMBED_FAILED    = "embed_failed"     # ETKDG produced no conformers
    NO_FORCE_FIELD  = "no_force_field"   # neither MMFF nor UFF covers it
    MINIMISE_FAILED = "minimise_failed"  # the force field errored
    ERROR           = "error"            # anything else, detail carries it


@dataclass
class PmiResult:
    """NPR coordinates plus everything needed to judge how much to trust them."""
    npr1: Optional[float] = None
    npr2: Optional[float] = None
    status: str = PmiStatus.ERROR
    detail: str = ""

    force_field: Optional[str] = None     # "MMFF94" | "UFF" | None
    requested_confs: int = 0
    embedded_confs: int = 0
    minimised_confs: int = 0
    converged_confs: int = 0

    best_energy: Optional[float] = None
    best_converged: Optional[bool] = None
    energy_min: Optional[float] = None
    energy_max: Optional[float] = None

    # Unweighted ensemble statistics over the conformers the convergence
    # policy allows; see conformer_pmi(). None / 0 when no coordinates.
    npr1_mean: Optional[float] = None
    npr2_mean: Optional[float] = None
    npr1_sd: Optional[float] = None
    npr2_sd: Optional[float] = None
    mean_over: int = 0

    @property
    def ok(self):
        """Whether NPR coordinates were produced at all."""
        return self.npr1 is not None and self.npr2 is not None

    @property
    def trusted(self):
        """Whether they came from a properly converged minimisation."""
        return self.status == PmiStatus.OK

    @property
    def coordinates(self):
        return self.npr1, self.npr2

    def coordinates_for(self, aggregate="lowest"):
        """(npr1, npr2) for one aggregation: "lowest" is the lowest-energy
        conformer (the same pair as .coordinates), "mean" the ensemble
        average. Anything else raises ValueError."""
        _check_aggregate(aggregate)
        if aggregate == "mean":
            return self.npr1_mean, self.npr2_mean
        return self.coordinates

    def as_dict(self):
        data = asdict(self)
        ensemble = {key: data.pop(key) for key in _ENSEMBLE_FIELDS}
        data["ok"] = self.ok
        data["trusted"] = self.trusted
        data.update(ensemble)
        return data

    def summary(self):
        """One line for a log."""
        if not self.ok:
            return f"{self.status}: {self.detail}" if self.detail else self.status
        return (f"{self.status} ff={self.force_field} "
                f"confs={self.converged_confs}/{self.minimised_confs}"
                f"/{self.embedded_confs} E={self.best_energy:.3f}"
                if self.best_energy is not None else
                f"{self.status} ff={self.force_field}")


def canonical_enantiomer_smiles(smiles):
    """
    Map a molecule and its mirror image to a single canonical representative.

    NPR1/NPR2 derive from the eigenvalues of the inertia tensor, which are
    invariant under reflection — so enantiomers are, by construction, the same
    point in PMI space. Conformer sampling does not respect that symmetry:
    ETKDG's chiral-volume constraints have opposite sign for the two forms, so
    a seeded run does not produce mirror-image ensembles, and the lowest-energy
    member of each can be a structurally different conformer. Canonicalising to
    one representative enforces the symmetry exactly, at no cost.

    Flips tetrahedral chiral tags only. Enantiomers share a key; diastereomers
    do not. Achiral molecules pass through as the plain canonical SMILES.
    Atropisomers and allenes are not handled.

    Returns None for unparseable input.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None

    canonical = Chem.MolToSmiles(mol)
    mirror = Chem.MolFromSmiles(canonical)

    flipped = False
    for atom in mirror.GetAtoms():
        tag = atom.GetChiralTag()
        if tag == ChiralType.CHI_TETRAHEDRAL_CW:
            atom.SetChiralTag(ChiralType.CHI_TETRAHEDRAL_CCW)
            flipped = True
        elif tag == ChiralType.CHI_TETRAHEDRAL_CCW:
            atom.SetChiralTag(ChiralType.CHI_TETRAHEDRAL_CW)
            flipped = True

    if not flipped:
        return canonical
    return min(canonical, Chem.MolToSmiles(mirror))


def _minimise(mol, max_iters):
    """
    Minimise every conformer with the best force field that covers the
    molecule.

    Returns (force_field_name, [(converged, energy, conf_id), ...]) or
    (None, []) when no force field applies. Routing is on the explicit
    HasAllMoleculeParams queries rather than on catching an exception: RDKit
    returns a (-1, -1.0) sentinel rather than raising when it cannot
    parameterise, so an exception-based fallback silently accepts nonsense.
    """
    conf_ids = [conf.GetId() for conf in mol.GetConformers()]

    for name, has_params, optimise in (
        ("MMFF94", AllChem.MMFFHasAllMoleculeParams, AllChem.MMFFOptimizeMoleculeConfs),
        ("UFF",    AllChem.UFFHasAllMoleculeParams,  AllChem.UFFOptimizeMoleculeConfs),
    ):
        try:
            if not has_params(mol):
                continue
        except Exception:
            continue

        try:
            results = optimise(mol, maxIters=max_iters)
        except Exception:
            continue

        # RDKit yields one (not_converged, energy) pair per conformer, in
        # conformer order. not_converged is 0 on success, 1 at the iteration
        # limit — the flag this protocol used to throw away.
        rows = [
            (int(flag) == 0, float(energy), conf_id)
            for conf_id, (flag, energy) in zip(conf_ids, results)
        ]
        if rows:
            return name, rows

    return None, []


def conformer_pmi(smiles, num_confs=PMI_NUM_CONFS, seed=PMI_SEED,
                  embed_max_iterations=PMI_EMBED_MAX_ITERATIONS,
                  minimise_max_iters=PMI_MINIMISE_MAX_ITERS,
                  accept_unconverged=None):
    """
    Run the protocol and return a PmiResult describing both the answer and
    its quality. See the module docstring for the convergence policy.

    Besides the lowest-energy conformer, the result carries the ensemble
    statistics npr1_mean / npr2_mean (arithmetic mean) and npr1_sd / npr2_sd
    (population standard deviation), each rounded to 4 dp, over `mean_over`
    conformers: the same set the selection policy lets compete, so the
    converged conformers if any converged, otherwise every minimised one when
    unconverged results are accepted. Statuses that return early carry none.

    It is a plain, unweighted conformer-ensemble mean. There is no Boltzmann
    weighting, because force-field energies of a gas-phase ensemble are not a
    reliable population estimate and weighting would collapse the average
    back onto the lowest-energy conformer the "lowest" method already
    reports. There is no RMSD pruning either, so the set is exactly the one
    the lowest-energy selection draws from. Every conformer's (NPR1, NPR2)
    lies in the NPR triangle, and the triangle is convex, so the mean point
    lies inside it too.
    """
    if accept_unconverged is None:
        accept_unconverged = ACCEPT_UNCONVERGED

    result = PmiResult(requested_confs=num_confs)

    try:
        parsed = Chem.MolFromSmiles(smiles) if isinstance(smiles, str) else None
        if parsed is None:
            result.status = PmiStatus.UNPARSEABLE
            result.detail = "RDKit could not parse the SMILES"
            return result
        if parsed.GetNumAtoms() == 0:
            # An empty or whitespace-only SMILES parses to a molecule with no
            # atoms rather than to None, and an atomless molecule has no
            # inertia tensor and therefore no shape.
            result.status = PmiStatus.UNPARSEABLE
            result.detail = "the SMILES describes no atoms"
            return result

        # Canonicalise atom order AND enantiomer, so that (a) the same molecule
        # embeds identically regardless of input representation (CSV string vs
        # Ketcher export) and (b) mirror-image pairs give identical NPR values.
        # ETKDG is seed-reproducible only for a fixed atom ordering.
        canonical = canonical_enantiomer_smiles(smiles)
        if canonical is None:
            result.status = PmiStatus.UNPARSEABLE
            result.detail = "canonicalisation failed"
            return result

        mol = Chem.MolFromSmiles(canonical)
        heavy = mol.GetNumHeavyAtoms()
        rotatable = rdMolDescriptors.CalcNumRotatableBonds(mol)
        if heavy > MAX_PMI_HEAVY_ATOMS or rotatable > MAX_PMI_ROT_BONDS:
            result.status = PmiStatus.TOO_LARGE
            result.detail = (f"{heavy} heavy atoms / {rotatable} rotatable bonds "
                             f"exceeds the {MAX_PMI_HEAVY_ATOMS}/{MAX_PMI_ROT_BONDS} guard")
            return result

        mol = Chem.AddHs(mol)

        params = AllChem.ETKDGv3()
        params.randomSeed = seed
        params.maxIterations = embed_max_iterations
        conf_ids = AllChem.EmbedMultipleConfs(mol, numConfs=num_confs, params=params)
        result.embedded_confs = len(conf_ids)
        if result.embedded_confs == 0:
            result.status = PmiStatus.EMBED_FAILED
            result.detail = (f"ETKDG produced no conformers in "
                             f"{embed_max_iterations} iterations")
            return result

        force_field, rows = _minimise(mol, minimise_max_iters)
        result.force_field = force_field
        result.minimised_confs = len(rows)

        if not rows:
            # Neither MMFF nor UFF covers this molecule. The embedded
            # coordinates exist, but nothing has minimised them, so there is
            # no "lowest-energy conformer" to report. Refusing is the only
            # honest answer — the previous code invented an energy of 0.0 for
            # every conformer and reported the first.
            result.status = PmiStatus.NO_FORCE_FIELD
            result.detail = ("neither MMFF94 nor UFF can parameterise this "
                             "molecule; no minimised conformer available")
            return result

        energies = [energy for _, energy, _ in rows]
        result.energy_min = round(min(energies), 4)
        result.energy_max = round(max(energies), 4)

        converged = [row for row in rows if row[0]]
        result.converged_confs = len(converged)

        if converged:
            # Policy 1: only converged conformers compete.
            best_converged, best_energy, best_id = min(converged, key=lambda r: r[1])
            result.status = PmiStatus.OK
            ensemble = converged
        elif accept_unconverged:
            # Policy 2: usable geometry, flagged as lower confidence.
            best_converged, best_energy, best_id = min(rows, key=lambda r: r[1])
            result.status = PmiStatus.NOT_CONVERGED
            ensemble = rows
            result.detail = (f"no conformer converged within {minimise_max_iters} "
                             f"{force_field} iterations; energies are upper bounds")
        else:
            result.status = PmiStatus.NOT_CONVERGED
            result.detail = (f"no conformer converged within {minimise_max_iters} "
                             f"{force_field} iterations and unconverged results "
                             f"are not accepted")
            return result

        result.best_energy = round(best_energy, 4)
        result.best_converged = bool(best_converged)
        result.npr1 = round(Descriptors3D.NPR1(mol, confId=best_id), 4)
        result.npr2 = round(Descriptors3D.NPR2(mol, confId=best_id), 4)

        # Ensemble average over the same conformer set the selection above
        # drew from. Unrounded per-conformer values; only the summary rounds.
        npr1s = [Descriptors3D.NPR1(mol, confId=cid) for _, _, cid in ensemble]
        npr2s = [Descriptors3D.NPR2(mol, confId=cid) for _, _, cid in ensemble]
        result.npr1_mean = round(statistics.fmean(npr1s), 4)
        result.npr2_mean = round(statistics.fmean(npr2s), 4)
        result.npr1_sd = round(statistics.pstdev(npr1s), 4)
        result.npr2_sd = round(statistics.pstdev(npr2s), 4)
        result.mean_over = len(ensemble)
        return result

    except Exception as exc:                      # pragma: no cover - defensive
        result.status = PmiStatus.ERROR
        result.detail = f"{type(exc).__name__}: {exc}"
        return result


def calculate_pmi(smiles, num_confs=PMI_NUM_CONFS, seed=PMI_SEED,
                  aggregate="lowest"):
    """
    NPR1/NPR2 for one molecule, or (None, None).

    The compact form every existing call site uses. Callers that need to know
    *why* a molecule failed, or how well the ensemble converged, should call
    conformer_pmi() and read the PmiResult.

    aggregate is "lowest" (the lowest-energy conformer, the published
    protocol and the default) or "mean" (the ensemble average); anything else
    raises ValueError before any conformer is embedded.
    """
    _check_aggregate(aggregate)
    return conformer_pmi(smiles, num_confs=num_confs,
                         seed=seed).coordinates_for(aggregate)
