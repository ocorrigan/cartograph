# Third-party notices

Cartograph's own code is released under the BSD 3-Clause licence (`LICENSE`).
It bundles the following third-party software, each under its own licence.
The data in `Background_Datasets/` and `Fragment_Libraries/` have their own
licences, given in the `LICENSE.md` file in each of those folders.

## Ketcher

- **Location:** `static/ketcher/` (version 3.12.0; the build's `popup`,
  `closable` and `duo` demo entry points are omitted, and every remaining
  file is unmodified)
- **Copyright:** EPAM Systems, Inc.
- **Licence:** Apache License, Version 2.0. The full text is in
  `licenses/Apache-2.0.txt`.
- **Source:** <https://github.com/epam/ketcher>
- The licences of the libraries bundled inside the Ketcher build are listed
  in the `*.LICENSE.txt` files in `static/ketcher/static/js/`.

## Plotly.js

- **Location:** `static/vendor/plotly-2.35.2.min.js` (version 2.35.2,
  unmodified; byte-identical to `dist/plotly.min.js` in the `plotly.js@2.35.2`
  npm package)
- **Copyright:** Copyright (c) 2021 Plotly, Inc
- **Licence:** MIT License. The full text is in
  `licenses/plotly.js-LICENSE.txt`, and the file's own licence header is
  retained.
- **Bundled libraries:** the minified build includes third-party libraries
  under their own MIT and BSD licences. Their notices, from the same
  npm package, are in `licenses/plotly.min.js.LICENSE.txt`.
- **Source:** <https://github.com/plotly/plotly.js>
