const INFO_CONTENT = {
    pmi: {
        title: "PMI Plot Tool",
        subtitle: "A visualisation of molecular shape",
        body: `
            <p>PMI stands for <strong>Principal Moments of Inertia</strong>. In simple terms, this
            tool tells you what "shape" a molecule is, roughly speaking whether it looks more like a
            <strong>rod</strong> (long and thin), a <strong>disc</strong> (flat), or a
            <strong>sphere</strong> (round and 3D).</p>
            <p>Each molecule is plotted as a single point inside a triangle, with the three corners
            representing a perfect rod, disc, or sphere. Where a compound sits tells you how close
            it is to each of these shapes.</p>
            <p>This is useful because molecular shape affects how a compound might behave, for
            example flatter, more rod-like molecules tend to be common in typical drug-like
            libraries, while more spherical, 3D-shaped molecules are often seen as desirable for
            exploring new chemical space or improving drug-likeness. This tool lets you quickly see
            how "3D" or "flat" your compounds are, and compare them across synthesis cycles or
            against reference compound sets.</p>
        `
    },
    umap: {
        title: "UMAP Plot Tool",
        subtitle: "A visualisation of chemical space",
        body: `
            <p>UMAP is a technique that takes complex information about each molecule's structure
            and lays every compound out on a simple 2D map, a bit like a map of chemical
            "neighbourhoods".</p>
            <p>Molecules that are structurally similar to one another end up placed close together
            on the map, so a compound's nearest neighbours are the ones most like it. This lets you
            see, at a glance, which of your compounds resemble each other and which resemble known
            reference compounds (for example, approved drugs or natural products).</p>
            <p>Only closeness carries meaning. How far apart two separate clusters sit, and where
            they appear on the map, are artefacts of the layout, so read the map for which
            compounds group together rather than for the distances between groups. It's a useful
            way to see whether your library falls into many distinct groups or clusters tightly
            around one type of structure, and whether your compounds group with established
            chemical collections.</p>
        `
    },
    properties: {
        title: "Physicochemical Properties Tool",
        subtitle: "Simple chemical descriptors, explained",
        body: `
            <p>This tool calculates a set of standard physicochemical properties for every
            compound and lets you compare their distributions across synthesis cycles or against
            reference datasets, using histograms, box plots or violin plots.</p>
            <p>Here's what each property means in plain terms:</p>
            <ul class="prop-list">
                <li><strong>MW (Molecular Weight):</strong> How heavy the molecule is, in Daltons.
                Bigger molecules have higher MW.</li>
                <li><strong>cLogP:</strong> A measure of how "greasy" (fat-loving) versus
                water-loving a molecule is. Higher values mean the molecule prefers fat/oil over
                water.</li>
                <li><strong>QED:</strong> A single score (0–1) estimating overall drug-likeness,
                combining several properties into one number, closer to 1 is more drug-like.</li>
                <li><strong>Aromatic Rings:</strong> The number of flat, ring-shaped
                "benzene-like" groups in the molecule.</li>
                <li><strong>Rotatable Bonds:</strong> The number of bonds that can freely spin,
                giving a sense of how flexible or floppy the molecule is.</li>
                <li><strong>TPSA (Polar Surface Area):</strong> The surface area of the molecule
                that is "polar" (attracted to water). This relates to how easily a compound might
                cross cell membranes.</li>
                <li><strong>Fsp3:</strong> The fraction of carbon atoms that are 3D
                (tetrahedral, "sp3") rather than flat. A higher Fsp3 generally means a more
                3D-shaped, less flat molecule.</li>
                <li><strong>Bertz Complexity:</strong> A score reflecting how structurally
                complex or intricate a molecule is, higher values mean a more complex structure.</li>
                <li><strong>HBD (H-Bond Donors):</strong> The number of hydrogen atoms attached to
                oxygen or nitrogen that can be "donated" to form hydrogen bonds.</li>
                <li><strong>HBA (H-Bond Acceptors):</strong> The number of oxygen or nitrogen
                atoms that can "accept" a hydrogen bond.</li>
            </ul>
            <p>Together, these properties give a quick health-check of your compounds' likely
            drug-like character, size, flexibility, and polarity.</p>
        `
    },
    about: {
        title: "About Cartograph",
        subtitle: "Version 1.0.0",
        body: `
            <p>Cartograph brings PMI shape analysis, UMAP chemical-space mapping and
            physicochemical property profiling together in one browser interface, for
            combinatorial and DNA-encoded library chemistry. It is free and open source.</p>
            <p><strong>Your data.</strong> Structures you draw, paste or upload are sent to this
            server so it can calculate results, which are sent straight back to your browser.
            Nothing you enter is saved to disk or to a database, and Cartograph uses no cookies,
            analytics or third-party services. To speed up repeat requests, calculated PMI values
            are kept in the server's memory until it next restarts.</p>
            <p>The server keeps a 14-day access log of the pages and features requested, with the
            time and a shortened IP address but no structures. If a structure fails to process,
            the first 60 characters of its SMILES may be written to the error log, which is
            overwritten as it fills.</p>
            <p>If your structures are confidential, run Cartograph on your own computer instead.
            The same version runs locally with Docker and sends nothing off your machine; see the
            <a href="https://github.com/ocorrigan/cartograph" target="_blank" rel="noopener">source
            repository</a> for instructions.</p>
            <p><strong>Citing Cartograph.</strong> If you use Cartograph in your work, please cite:
            Corrigan, O. J.; Allinson, S. L.; Docherty, J. H.
            <em>Cartograph: From Scaffold to Chemical Space</em>. ChemRxiv <strong>2026</strong>.
            DOI: <a href="https://doi.org/10.26434/chemrxiv.15014540/v1" target="_blank"
            rel="noopener">10.26434/chemrxiv.15014540/v1</a>. This content is a preprint and
            has not been peer-reviewed.</p>
            <p><strong>Source and licence.</strong> Source code on
            <a href="https://github.com/ocorrigan/cartograph" target="_blank" rel="noopener">GitHub</a>,
            released under the BSD 3-Clause licence. Bundled Ketcher and Plotly keep their own
            licences.</p>
            <p><strong>Data sources.</strong> The building-block and large functional-group
            fragment libraries are derived from the Molport In-stock Building Block Database
            (&copy; Molport, CC BY-NC 4.0) and may not be used commercially. The reference
            collections come from ChEMBL (EMBL-EBI, CC BY-SA 3.0), ZINC22 (UCSF), GDB-13
            (Reymond group, University of Bern, CC BY 4.0), the NCI Open Database (NCI
            Developmental Therapeutics Program), DOS-DEL (Gerry <em>et al.</em>, via
            coleygroup/del_qsar, MIT) and KinDEL (insitro, non-commercial use only). All were
            standardised and sampled for Cartograph; the licence files in the source repository
            give the full terms.</p>
            <p><strong>Hosting and contact.</strong> Cartograph is hosted on Oracle Cloud, on a
            server in London. Questions and bug reports: Dr Jamie Docherty
            (<a href="mailto:j.docherty2@lancaster.ac.uk">j.docherty2@lancaster.ac.uk</a>) or the
            repository's issue tracker.</p>
        `
    }
};

// ── Actions ──────────────────────────────────────────────────────────
// The handlers this page's data-on-<event> markup names, bound by
// actions.js. Each adapter takes (event, el, arg): el is the element
// carrying the attribute, arg its data-arg or null.
// openTool follows only paths on this site, under /static/.
registerActions({
    closeInfo:           () => closeInfo(),
    closeInfoOnBackdrop: (event, el) => { if (event.target === el) closeInfo(); },
    openTool:            (event, el, arg) => {
        if (typeof arg === 'string' && arg.startsWith('/static/')) {
            location.href = arg;
        } else {
            console.error(`actions: openTool refused "${arg}"`);
        }
    },
    showToolInfo:        (event, el, arg) => { event.stopPropagation(); showInfo(arg); },
});

function showInfo(key) {
    // INFO_CONTENT is authored static markup defined as a const literal above,
    // keyed by the fixed strings the page's own buttons pass in. Nothing a
    // user or a CSV controls reaches it, which is why this is the one
    // innerHTML assignment in the app.
    const info = INFO_CONTENT[key];
    if (!info) return;
    document.getElementById('infoModalTitle').textContent = info.title;
    document.getElementById('infoModalSubtitle').textContent = info.subtitle;
    document.getElementById('infoModalBody').innerHTML = info.body;
    document.getElementById('infoModalOverlay').classList.add('active');
}

function closeInfo() {
    document.getElementById('infoModalOverlay').classList.remove('active');
}

document.addEventListener('keydown', function(e) {
    if (e.key === 'Escape') closeInfo();
});
