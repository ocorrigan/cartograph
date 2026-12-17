"""Deterministic structure generation: coupling, enumeration, validation.

Nothing
here calculates PMI or descriptors - a product is a canonical SMILES plus
its R-group provenance, and every enumeration endpoint agrees on that.

`_bad_request` and the validators that use it build JSONResponse objects,
which is why FastAPI appears in an otherwise chemistry-only module.
"""

import random

from fastapi.responses import JSONResponse
from rdkit import Chem

from cartograph.config import (
    ATTEMPT_MULTIPLIER,
    FRAG_POOL_MULTIPLIER,
    MAX_FRAGS_PER_RGROUP,
    MAX_PRODUCTS,
    STALL_LIMIT,
    log,
)
from cartograph.errors import disallowed_scaffold_message, logger, short_smiles
from cartograph.fg_filters import (
    catalogue_hash,
    is_excluded,
    library_fg_ids,
    load_fg_catalogue,
)
from cartograph.fragments import FRAGMENT_SOURCES
from cartograph.standardise import disallowed_elements, has_dummy_atoms


# ── R group substitution ─────────────────────────────────────────────
# ── Attachment chemistry ─────────────────────────────────────────────
# An R group is a wildcard atom joined to its molecule by exactly one bond.
# Coupling replaces the two wildcards — one on the scaffold, one on the
# fragment — with a single bond between the atoms they were attached to.
#
# The compatibility rule is deliberately narrow: *both* attachment bonds must
# be plain single bonds. That is the only case this application supports, and
# the only case where "delete the two wildcards and join what's left" is
# chemically meaningful. A double or triple attachment bond describes a
# fragment that shares two or three electron pairs with the scaffold, which is
# a different operation entirely; an aromatic attachment bond describes a
# wildcard that is part of a ring system, which cannot be removed at all.
# Anything outside the rule is rejected — on the scaffold side by
# parse_scaffold, with an error naming the R group, before enumeration starts.
SUPPORTED_ATTACHMENT_BOND = Chem.BondType.SINGLE

_BOND_TYPE_LABELS = {
    Chem.BondType.DOUBLE:   "double",
    Chem.BondType.TRIPLE:   "triple",
    Chem.BondType.AROMATIC: "aromatic",
    Chem.BondType.DATIVE:   "dative",
    Chem.BondType.QUADRUPLE: "quadruple",
}

# molzip pairs dummy atoms by matching atom-map number.
_MOLZIP_PARAMS = Chem.MolzipParams()
_MOLZIP_PARAMS.label = Chem.MolzipLabel.AtomMapNumber


def attachment_bond(wildcard):
    """The one bond joining a wildcard atom to the rest of its molecule, or
    None when it does not have exactly one (unattached, or embedded in a
    chain or ring — neither is an attachment point)."""
    bonds = wildcard.GetBonds()
    return bonds[0] if len(bonds) == 1 else None


def unsupported_bond_label(bond):
    """A short name for an attachment bond this application cannot couple
    ('double', 'aromatic', …), or None if the bond is a plain single bond and
    therefore fine. The aromatic flag is checked separately from the bond type
    because RDKit can mark a bond aromatic while still typing it SINGLE."""
    if bond.GetIsAromatic():
        return "aromatic"
    bond_type = bond.GetBondType()
    if bond_type != SUPPORTED_ATTACHMENT_BOND:
        return _BOND_TYPE_LABELS.get(bond_type, str(bond_type).lower())
    return None


def substitute_rgroup(scaffold_mol, frag_smiles, position):
    """
    Couple one fragment onto the scaffold's `position` attachment point.

    Both wildcards' attachment bonds are inspected and must satisfy the
    compatibility rule above; anything else returns None rather than guessing.

    The join itself is RDKit's molzip, which forms the new bond and carries
    the surrounding chemistry across intact: bond orders, aromatic ring
    perception, bond direction (the / and \\ markers that encode E/Z), and the
    chiral tags on the atoms either side of the join. The hand-rolled
    combine/AddBond/RemoveAtom this replaced could not: it hard-coded a SINGLE
    bond regardless of what it was replacing, and deleting the wildcard
    invalidated the neighbouring double bond's stereo-atom references, so
    'C/C=C/[*:1]' and 'C/C=C\\\\[*:1]' both silently enumerated to the same
    stereochemistry-free product.

    Returns the product Mol, or None if the coupling is not possible.
    """
    frag_mol = Chem.MolFromSmiles(frag_smiles)
    if frag_mol is None:
        return None

    # Scaffold side: the wildcard carrying this position's map number. Other
    # positions' wildcards stay put — molzip leaves an unpaired label alone,
    # which is what lets build_product substitute one position at a time.
    scaffold_wildcard = next(
        (a for a in scaffold_mol.GetAtoms()
         if a.GetAtomicNum() == 0 and a.GetAtomMapNum() == position),
        None,
    )
    if scaffold_wildcard is None:
        return None

    scaffold_bond = attachment_bond(scaffold_wildcard)
    if scaffold_bond is None or unsupported_bond_label(scaffold_bond):
        return None

    # Fragment side: exactly one wildcard, written in the libraries as a bare
    # '*'. Its attachment bond has to clear the same rule.
    frag_wildcards = [a for a in frag_mol.GetAtoms() if a.GetAtomicNum() == 0]
    if len(frag_wildcards) != 1:
        return None

    frag_bond = attachment_bond(frag_wildcards[0])
    if frag_bond is None or unsupported_bond_label(frag_bond):
        return None

    # Label the fragment's wildcard to match the scaffold's so molzip pairs
    # the two. frag_mol was just parsed here, so this mutates nobody else's
    # copy.
    frag_wildcards[0].SetAtomMapNum(position)

    try:
        product = Chem.molzip(Chem.CombineMols(scaffold_mol, frag_mol),
                              _MOLZIP_PARAMS)
        Chem.SanitizeMol(product)

        # Re-perceive stereochemistry against the *product*. molzip carries the
        # inputs' chiral tags across verbatim, but coupling can make an atom
        # stop being a stereocentre — a fragment written [*][C@@]1(c2ccccc2)CCNC1
        # has two identical phenyls once a phenyl scaffold is attached, so its
        # tag becomes meaningless. cleanIt drops exactly those and keeps the
        # genuine ones. Without it the same molecule could canonicalise two
        # ways depending on which fragment built it, which would defeat the
        # de-duplication every enumeration endpoint relies on.
        Chem.AssignStereochemistry(product, cleanIt=True, force=True)
        return product
    except Exception:
        return None


# ── R Group enumeration ──────────────────────────────────────────────
# Tunables shared by every enumeration endpoint.

# Seed for the fragment sampler. None means fresh entropy per run, so
# enumerating the same scaffold twice explores a different slice of the
# combinatorial space each time — which is the point of sampling: re-running is
# how a chemist sees more of the library. Set to an int to pin a run and get
# the same products back every time.
#
# A user can opt in to seeded enumeration per request. A seeded run gives each
# R-group its own `random.Random`, derived from (seed, R-group label) by
# `RGroupStreams`, and that one stream draws both the truncation of an
# oversized pool and every per-attempt pick for that R-group. R1's picks then
# depend only on the seed, R1's label and R1's fragment list — not on how many
# other R-groups the scaffold has, nor on which couplings fail — so attempt k
# on scaffold A and attempt k on scaffold B use the same building blocks
# wherever their libraries match. Unseeded stays the default.
#
# Note this is *sampling* randomness only. The chemistry stays reproducible:
# a given product always has the same canonical SMILES, and PMI_SEED still
# fixes the conformer ensemble, so any product that does appear carries the
# same NPR coordinates it would in any other run.


class RGroupStreams:
    """The per-R-group random streams of one seeded enumeration run.

    `streams(position)` is R{position}'s own `random.Random`, created on first
    use and then reused, so the truncation draw in `_prepare_enumeration` and
    the per-attempt draws in `ProductEnumerator.products()` come from one
    continuous stream. Each stream is seeded from a string, which Python turns
    into a seed through SHA-512 — deterministic across processes, unlike
    `hash()`, which is randomised per process.

    Request-local by construction: build one per run, never share it, and
    never touch the global `random` module."""

    def __init__(self, seed):
        self.seed     = seed
        self._streams = {}

    def __call__(self, position):
        if position not in self._streams:
            self._streams[position] = random.Random(
                f"cartograph-enum:{self.seed}:R{position}")
        return self._streams[position]


def rgroup_streams(seed):
    """RGroupStreams for a seeded run, or None for an unseeded one."""
    return None if seed is None else RGroupStreams(seed)


def _max_unique_products(frag_lists):
    """Combinatorial ceiling: the most distinct products these fragment lists
    can possibly make. Used to clamp the target so the loop never chases more
    unique products than actually exist."""
    total = 1
    for fl in frag_lists:
        total *= len(fl)
    return total


def build_product(scaffold_mol, positions, combo):
    """
    The structure-generation primitive: couple one fragment onto each
    attachment point and return the product's canonical SMILES.

    Returns None if any coupling failed, the product still carries a
    wildcard (an incomplete coupling), or it contains an element outside
    the element policy (ALLOWED_ELEMENTS). Pure 2D work — no conformers, no
    descriptors, no PMI — so every enumeration endpoint agrees on exactly what
    counts as a valid product regardless of what it later does with it.
    """
    try:
        current = scaffold_mol
        for pos, frag in zip(positions, combo):
            current = substitute_rgroup(current, frag["smiles"], pos)
            if current is None:
                return None
        # The shared predicate, not a local copy of the same expression.
        # A product carrying an attachment point is an incomplete coupling,
        # and every route that measures it would treat the wildcard as a
        # zero-valence atom.
        if has_dummy_atoms(current):
            return None                       # residual wildcard — bad coupling
        # Enumeration must not produce molecules the analysis routes refuse.
        if disallowed_elements(current):
            return None                       # element policy — e.g. boron
        return Chem.MolToSmiles(current)
    except Exception:
        return None


def product_record(positions, combo, product_smiles):
    """Canonical product SMILES plus the R-group provenance that produced it.
    The single shape every enumeration endpoint returns, before any endpoint-
    specific numbers (PMI, properties) are merged in."""
    return {
        "name": ", ".join(
            f"R{pos}={frag['name']}" for pos, frag in zip(positions, combo)
        ),
        "smiles": product_smiles,
        "rgroups": [
            {"position": pos, "name": frag["name"], "smiles": frag["smiles"]}
            for pos, frag in zip(positions, combo)
        ],
    }


class ProductEnumerator:
    """
    Deterministic structure-generation core shared by every enumeration
    endpoint.

    Lazily yields unique, fully-substituted products as
    `product_record()` dicts — canonical SMILES and R-group provenance only.
    It never generates a conformer, so a molecule that is perfectly valid in 2D
    is never dropped here on account of 3D embedding; endpoints that *want*
    3D numbers layer them on top (see `mark_rejected`).

    Fragment combinations are drawn from private `random.Random` instances
    rather than the global `random` module, so sampling here can never be
    perturbed by — or perturb — anything else in the process. With `seed=None`
    and no `streams` (the default, and what an unseeded request gets) each run
    draws from one fresh, unseeded RNG and explores a different slice of the
    combinatorial space.

    Seeded enumeration is opt-in. Pass `streams` (an `RGroupStreams`, the same
    object `_prepare_enumeration` truncated each pool with) or a bare int
    `seed`, and every R-group draws from its own stream derived from
    (seed, R-group label). Each attempt takes exactly one pick from every
    stream, whatever happens to the coupling, so R1's pick at attempt k
    depends only on the seed, R1's label and R1's fragment list: two scaffolds
    enumerated with the same seed and the same R1 libraries draw the same R1
    building block at every attempt index. A bare `seed` builds fresh streams,
    which is equivalent only when no pool was truncated; the endpoints pass
    `streams` so truncation and the draws share one stream per R-group.

    Because it is a generator the consumer controls pacing, which is what lets
    the streaming endpoints interleave `await` points and abandon the run the
    moment a client disconnects — simply stop iterating.
    """

    def __init__(self, mol, positions, frag_lists, max_products, seed=None,
                 streams=None):
        self.mol        = mol
        self.positions  = positions
        self.frag_lists = frag_lists

        # Clamp the target to what's actually achievable. Asking for more
        # unique products than the fragment combinations can produce would
        # otherwise spin uselessly until the hard attempt ceiling. `requested`
        # keeps what the user asked for so the UI can explain any shortfall.
        self.requested    = max_products
        self.achievable   = min(max_products, MAX_PRODUCTS,
                                _max_unique_products(frag_lists))
        self.max_attempts = self.achievable * ATTEMPT_MULTIPLIER

        if streams is None:
            streams = rgroup_streams(seed)
        elif seed is not None and seed != streams.seed:
            raise ValueError("seed and streams.seed disagree")
        self._streams   = streams
        self.seed       = None if streams is None else streams.seed
        self._rng       = random.Random() if streams is None else None
        self._seen      = set()   # canonical SMILES already yielded
        self._since_new = 0       # consecutive tries that produced no new product

        self.attempts   = 0
        self.accepted   = 0
        self.failed     = 0
        self.duplicates = 0
        self.out_of_range = 0

    def mark_rejected(self):
        """Tell the enumerator the product it just yielded was discarded
        downstream (e.g. conformer generation failed for it). It stops counting
        toward the target and is reported as a failure, so the run keeps
        looking rather than returning short."""
        self.accepted -= 1
        self.failed   += 1

    def mark_out_of_range(self):
        """Like `mark_rejected`, for a product discarded downstream because
        its properties fell outside the ranges the user asked for. It stops
        counting toward the target, but is counted as `out_of_range` rather
        than `failed`: the product itself was fine."""
        self.accepted     -= 1
        self.out_of_range += 1

    def products(self):
        """Yield unique product records until the target is met, the attempt
        ceiling is hit, or the run stalls."""
        log(f"Target: {self.achievable} products (max {self.max_attempts} "
            f"attempts, stall limit {STALL_LIMIT})")

        while (self.accepted < self.achievable
               and self.attempts < self.max_attempts
               and self._since_new < STALL_LIMIT):

            if self._streams is None:
                combo = tuple(self._rng.choice(fl) for fl in self.frag_lists)
            else:
                combo = tuple(self._streams(pos).choice(fl)
                              for pos, fl in zip(self.positions, self.frag_lists))
            self.attempts += 1

            product_smi = build_product(self.mol, self.positions, combo)
            if product_smi is None:
                self.failed += 1; self._since_new += 1; continue   # bad coupling, leftover wildcard or disallowed element

            if product_smi in self._seen:
                self.duplicates += 1; self._since_new += 1; continue
            self._seen.add(product_smi)

            self._since_new = 0
            self.accepted  += 1
            yield product_record(self.positions, combo, product_smi)

    def summary(self, **extra):
        """Run statistics, in the shape every enumeration endpoint reports."""
        rate = self.accepted / self.attempts * 100 if self.attempts > 0 else 0
        log(f"Complete: {self.accepted} of {self.achievable} achievable "
            f"({self.attempts} attempts, {rate:.1f}% success)")
        return {
            "requested":    self.requested,
            "total_combos": self.attempts,
            "successful":   self.accepted,
            "failed":       self.failed,
            "duplicates":   self.duplicates,
            "hit_target":   self.accepted >= self.requested,
            "success_rate": round(rate, 1),
            "seed":         self.seed,
            "sampling":     "random" if self.seed is None else "seeded",
            **extra,
        }


# ── Enumeration request validation ───────────────────────────────────
# Everything below fails fast with a 400 naming the R groups at fault. That
# matters more here than in most validation: an enumeration request that is
# merely *wrong* rather than malformed does not raise — it produces a run that
# either quietly yields nothing after every attempt, or (worse, see
# `_check_wildcards`) yields chemically wrong products that go on to be scored
# and plotted. A drawn scaffold has no schema for FastAPI to check, so these
# are the only place those mistakes get caught.

def _rlabels(positions):
    """'R1, R3' — for naming affected R groups in an error message."""
    return ", ".join(f"R{p}" for p in sorted(positions))


def _bad_request(*messages):
    return JSONResponse(status_code=400, content={"error": " ".join(messages)})


def _check_wildcards(wildcards):
    """
    Every way a scaffold's attachment points can be drawn wrong, as a list of
    error messages (empty when they are all sound).

    Takes the wildcard atoms as a *list*, deliberately: folding them into a
    {map number: atom index} dict — as this code used to — silently discards
    every problem here, because a dict keeps one entry per map number and drops
    unmapped atoms entirely.

    Terminality is the check that matters most. `substitute_rgroup` bonds the
    fragment to the wildcard's first non-wildcard neighbour and then deletes
    the wildcard, so a wildcard with two bonds has its *other* bond silently
    severed: 'c1ccccc1[*:1]C' enumerates to 'C.Cc1ccccc1', a disconnected
    methane, and the ring scaffold 'C1CC[*:1]CC1' opens to 'CCCCCC'. Neither
    keeps a wildcard, so build_product() accepts both, and the wrong molecule
    is scored and plotted as though it were the one drawn.
    """
    problems = []

    unmapped = [a for a in wildcards if a.GetAtomMapNum() <= 0]
    if unmapped:
        problems.append(
            f"{len(unmapped)} attachment point(s) have no R number. Number every "
            f"R group (R1, R2, …) in Ketcher, or delete the unused ones."
        )

    mapped = [a for a in wildcards if a.GetAtomMapNum() > 0]

    detached = sorted({a.GetAtomMapNum() for a in mapped if a.GetDegree() == 0})
    if detached:
        problems.append(
            f"{_rlabels(detached)} not bonded to the scaffold."
        )

    branching = sorted({a.GetAtomMapNum() for a in mapped if a.GetDegree() > 1})
    if branching:
        problems.append(
            f"{_rlabels(branching)} bonded to more than one atom. An R group must "
            f"sit at the end of a single bond, or substituting it would break the "
            f"scaffold apart."
        )

    map_nums = [a.GetAtomMapNum() for a in mapped]
    repeated = sorted({n for n in map_nums if map_nums.count(n) > 1})
    if repeated:
        problems.append(
            f"{_rlabels(repeated)} used by more than one attachment point. Give "
            f"every R group a distinct number."
        )

    # Attachment bond type. Only a plain single bond can be coupled (see
    # SUPPORTED_ATTACHMENT_BOND). Caught here rather than during enumeration
    # so the user is told what to redraw: substitute_rgroup would otherwise
    # refuse every fragment and the run would end with nothing and no reason.
    unsupported = {}
    for atom in mapped:
        bond = attachment_bond(atom)
        if bond is None:
            continue                     # degree already reported above
        label = unsupported_bond_label(bond)
        if label:
            unsupported.setdefault(label, []).append(atom.GetAtomMapNum())

    for label, positions in sorted(unsupported.items()):
        article = "an" if label[0] in "aeiou" else "a"
        problems.append(
            f"{_rlabels(positions)} attached by {article} {label} bond. Only "
            f"single attachment bonds are supported. Redraw the R group on a "
            f"single bond."
        )

    return problems


def parse_scaffold(scaffold_smiles):
    """
    Parse a drawn scaffold and return its R-group attachment points.

    Returns (mol, positions, error). `positions` is the sorted list of atom-map
    numbers, one per attachment point; `error` is a 400 JSONResponse the caller
    returns unchanged when the scaffold cannot be enumerated.
    """
    try:
        clean = scaffold_smiles.split("|")[0].strip()
        mol   = Chem.MolFromSmiles(clean)
    except Exception:
        logger.exception("Scaffold could not be parsed: %s",
                         short_smiles(scaffold_smiles))
        return None, None, _bad_request(
            f"The scaffold ({short_smiles(scaffold_smiles)}) could not be "
            f"read, so nothing was enumerated. Redraw it in Ketcher; an "
            f"unclosed ring or an unbalanced bracket is the usual cause.")

    if mol is None:
        return None, None, _bad_request(
            "Could not parse scaffold. Please redraw it in Ketcher."
        )

    wildcards = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 0]
    if not wildcards:
        return None, None, _bad_request(
            "No R group attachment points found. Mark at least one position as "
            "an R group in Ketcher."
        )

    problems = _check_wildcards(wildcards)
    if problems:
        return None, None, _bad_request(*problems)

    # Every product inherits the scaffold's atoms, so a disallowed element
    # here would fail build_product() on every attempt and the run would
    # stall at "0 of N" with no explanation. Refuse it up front instead.
    bad_elements = disallowed_elements(mol)
    if bad_elements:
        return None, None, _bad_request(disallowed_scaffold_message(bad_elements))

    positions = sorted(a.GetAtomMapNum() for a in wildcards)
    log(f"Scaffold: {Chem.MolToSmiles(mol)}")
    log(f"Attachment points: {positions}")
    return mol, positions, None


def frag_pool_cap(max_products, n_rgroups, floor):
    """Fragments to keep per R group so the combination space is about
    FRAG_POOL_MULTIPLIER times the requested product count, never below
    `floor`. Integer arithmetic only: a float nth root can land a unit off.

    A pool whose combinations only just cover the target cannot reliably
    supply it: every duplicate draw is wasted, and towards the end almost
    every draw is a duplicate, so the run hits STALL_LIMIT short of the
    target. Five times over keeps duplicates rare and the stall limit
    negligible. Every R group gets the same cap, the smallest k with
    k ** n_rgroups at least the wanted combination count.

    `floor` is passed in, not read here, so callers (and tests that
    monkeypatch MAX_FRAGS_PER_RGROUP) control it."""
    target = max(1, int(max_products))
    n      = max(1, int(n_rgroups))
    want   = FRAG_POOL_MULTIPLIER * target
    if n > 1:
        k = 1
        while k ** n < want:
            k += 1
        want = k
    return max(floor, want)


def _resolve_rgroup_fragments(rg, all_libs, rng, canonical_order=False,
                              cap=MAX_FRAGS_PER_RGROUP):
    """The fragment pool for one R-group spec, sampled down to `cap`
    (default MAX_FRAGS_PER_RGROUP; _prepare_enumeration passes the
    frag_pool_cap for the run). Assumes its library keys have already been
    checked.

    `rng` is the request's own `random.Random`, never the global module, so
    concurrent enumerations on the heavy pool cannot perturb each other.

    `canonical_order` (set for seeded runs) sorts the pool by (name, smiles)
    before any draw. Unsorted, the order follows the order the request lists
    its libraries in, so the same libraries picked in a different order would
    give a seeded run different picks. Sorted, the pool is a pure function of
    the library files and the FG-exclusion set. Different FG exclusions still
    mean a different list, and so different picks for the same seed."""
    frags = [
        {"name": frag["name"], "smiles": frag["smiles"]}
        for lib_key in rg.libraries
        for frag in all_libs[lib_key]
    ]
    # Exclusion comes before the `cap` draw, so the sample is
    # drawn from what is left and stays full-sized. getattr keeps callers that
    # build their own spec without exclude_fg working unchanged.
    exclude = getattr(rg, "exclude_fg", None) or []
    if exclude:
        total = len(frags)
        frags = _drop_excluded(rg.source, rg.libraries, all_libs, exclude)
        log(f"R{rg.position} ({rg.source}): excluded {total - len(frags)} "
            f"of {total} fragments ({', '.join(exclude)})")
    if canonical_order:
        frags.sort(key=lambda f: (f["name"], f["smiles"]))
    if len(frags) > cap:
        log(f"R{rg.position} ({rg.source}): sampled {cap} "
            f"from {len(frags)} (pool cap)")
        return rng.sample(frags, cap)
    log(f"R{rg.position} ({rg.source}): {len(frags)} fragments")
    return frags


def _drop_excluded(source_key, library_keys, all_libs, exclude):
    """The fragments of the given libraries, in order, less any that contain an
    excluded functional group. Matches come from the per-library memo in
    cartograph.fg_filters, so each library is only ever matched once."""
    kept = []
    for lib_key in library_keys:
        fragments = all_libs[lib_key]
        matches = library_fg_ids(source_key, lib_key, fragments)
        kept.extend(
            {"name": frag["name"], "smiles": frag["smiles"]}
            for frag, matched in zip(fragments, matches)
            if not is_excluded(matched, exclude)
        )
    return kept


def count_kept_fragments(source_key, library_keys, exclude):
    """(total, kept) for one R-group selection: how many fragments its
    libraries hold, and how many survive the exclusions. Library keys must
    already have been checked."""
    all_libs = FRAGMENT_SOURCES[source_key]["libraries"]
    total = sum(len(all_libs[k]) for k in library_keys)
    if not exclude:
        return total, total
    return total, len(_drop_excluded(source_key, library_keys, all_libs, exclude))


def _fg_labels(ids):
    catalogue = load_fg_catalogue()
    return "; ".join(catalogue[i]["label"] if i in catalogue else i for i in ids)


def fg_exclusion_provenance(req):
    """The fg_exclusions record for a completed run, or None when no R group
    excluded anything, so a run without exclusions reports exactly what it
    always did."""
    by_position = {
        str(rg.position): list(rg.exclude_fg)
        for rg in req.r_groups
        if getattr(rg, "exclude_fg", None)
    }
    if not by_position:
        return None
    return {"catalogue_version": catalogue_hash(), "by_position": by_position}


def _prepare_enumeration(req, streams=None):
    """
    Shared front-end for every enumeration endpoint. Parses the scaffold,
    validates the requested R groups against it, and builds each one's
    fragment list.

    `streams` is the run's `RGroupStreams` for a seeded run: each R-group's
    pool is then put in canonical order and truncated with that R-group's own
    stream, which the caller hands on to `ProductEnumerator`. None (the
    default) keeps truncation a fresh, unseeded draw.

    The requested positions must equal the scaffold's positions exactly — no
    more, no fewer. A missing one leaves a wildcard in every product, so the
    run yields nothing; an extra one names a wildcard that isn't there, so
    every substitution fails. Both used to surface as a 0-result run with no
    explanation after the user had waited out every attempt.

    Returns a 4-tuple (error, mol, positions, frag_lists), positions sorted:
      - on success: (None, mol, [positions...], [fragment-lists...])
      - on failure: (JSONResponse, None, None, None) -- caller returns the error
    """
    mol, scaffold_positions, error = parse_scaffold(req.scaffold_smiles)
    if error is not None:
        return error, None, None, None

    problems  = []
    requested = [rg.position for rg in req.r_groups]
    on_scaffold = set(scaffold_positions)

    repeated = sorted({p for p in requested if requested.count(p) > 1})
    if repeated:
        problems.append(
            f"{_rlabels(repeated)} configured more than once. Each attachment "
            f"point may only be configured once."
        )

    extra = sorted(set(requested) - on_scaffold)
    if extra:
        problems.append(
            f"{_rlabels(extra)} not on the scaffold, which has "
            f"{_rlabels(on_scaffold)}. Remove the unused selection, or add the "
            f"attachment point in Ketcher."
        )

    missing = sorted(on_scaffold - set(requested))
    if missing:
        problems.append(
            f"{_rlabels(missing)} on the scaffold have no library selected. "
            f"Assign a library to every R group, or remove the unused "
            f"attachment point in Ketcher."
        )

    # Per-group library resolution. Positions already reported as extra or
    # repeated are skipped so one mistake produces one message, not several.
    resolved     = {}
    no_libraries = []
    bad_sources  = []
    bad_keys     = []
    empty_libs   = []
    all_excluded = []

    # Request-local and, unless the run is seeded, deliberately unseeded:
    # truncation stays a fresh random draw per run, and never shares the
    # process-global stream.
    rng = random.Random() if streams is None else None

    # One cap for every R group, sized from the requested product count.
    # MAX_FRAGS_PER_RGROUP is read as this module's global at call time, so
    # a monkeypatched floor is honoured.
    cap = frag_pool_cap(req.max_products, len(req.r_groups),
                        MAX_FRAGS_PER_RGROUP)

    for rg in req.r_groups:
        if rg.position not in on_scaffold or rg.position in repeated:
            continue

        if not rg.libraries:
            no_libraries.append(rg.position)
            continue

        if rg.source not in FRAGMENT_SOURCES:
            bad_sources.append((rg.position, rg.source))
            continue

        all_libs = FRAGMENT_SOURCES[rg.source]["libraries"]
        unknown  = [k for k in rg.libraries if k not in all_libs]
        if unknown:
            bad_keys.append((rg.position, unknown))
            continue

        if streams is None:
            frags = _resolve_rgroup_fragments(rg, all_libs, rng, cap=cap)
        else:
            frags = _resolve_rgroup_fragments(rg, all_libs, streams(rg.position),
                                              canonical_order=True, cap=cap)
        if not frags:
            # An empty pool the user's exclusions caused is a different fix
            # from an empty library, so it gets its own message.
            exclude = getattr(rg, "exclude_fg", None) or []
            total   = sum(len(all_libs[k]) for k in rg.libraries)
            if exclude and total:
                all_excluded.append((rg.position, total, exclude))
            else:
                empty_libs.append(rg.position)
            continue

        resolved[rg.position] = frags

    if no_libraries:
        problems.append(
            f"{_rlabels(no_libraries)} have no fragment library selected."
        )
    for position, source in bad_sources:
        problems.append(
            f"R{position} names an unknown fragment source '{source}'. "
            f"Valid sources: {', '.join(sorted(FRAGMENT_SOURCES))}."
        )
    for position, unknown in bad_keys:
        problems.append(
            f"R{position} names {len(unknown)} unknown fragment "
            f"librar{'y' if len(unknown) == 1 else 'ies'}: "
            f"{', '.join(repr(k) for k in unknown[:3])}"
            f"{', …' if len(unknown) > 3 else ''}."
        )
    if empty_libs:
        problems.append(
            f"{_rlabels(empty_libs)} resolved to an empty fragment library."
        )
    for position, total, exclude in all_excluded:
        problems.append(
            f"R{position}: all {total} fragments in the selected libraries "
            f"contain an excluded group: {_fg_labels(exclude)}. Untick an "
            f"exclusion or add a library."
        )

    if problems:
        return _bad_request(*problems), None, None, None

    positions  = sorted(resolved)
    frag_lists = [resolved[p] for p in positions]
    return None, mol, positions, frag_lists
