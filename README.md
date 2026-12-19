# NMR-Explorer (test site)

Interactive NMR teaching tool: 18 lessons in five parts which also includes 2D NMR with live plots and a SMILES/drawing → spectrum explorer. Runs fully in the browser.

- Explorer: `index.html` · Lessons: `lessons.html`

Contains information from nmrshiftdb2 (www.nmrshiftdb.org), used under the nmrshiftdb2 data licence (`data/NMRSHIFTDB2_DATA_LICENCE.md`); S. Kuhn, N. E. Schlörer, *Magn. Reson. Chem.* 2015, 53, 582. Solvent/impurity shifts: Fulmer et al., *Organometallics* 2010, 29, 2176. OpenChemLib (BSD-3, `LICENSE_OpenChemLib.txt`). Code: MIT (`LICENSE.txt`).

This repository only holds the published site files: each page's JavaScript is bundled into one classic script (`app.bundle.js`, `lessons.bundle.js`) for wider browser support.
