# NMR-Explorer (test site)

NMR-Explorer teaches NMR in the browser. It has 18 lessons in five parts, the last part on 2D NMR, each with a live plot, and an explorer that predicts the spectrum of a molecule you type as SMILES or draw. Nothing needs to be installed.

Explorer: `index.html`. Lessons: `lessons.html`.

Contains information from nmrshiftdb2 (www.nmrshiftdb.org), used under the nmrshiftdb2 data licence (`data/NMRSHIFTDB2_DATA_LICENCE.md`); S. Kuhn, N. E. Schlörer, *Magn. Reson. Chem.* 2015, 53, 582. Solvent and impurity shifts: Fulmer et al., *Organometallics* 2010, 29, 2176. OpenChemLib (BSD-3, `LICENSE_OpenChemLib.txt`). Code: MIT (`LICENSE.txt`).

This repository holds the published site only. The JavaScript for each page is bundled into one plain script (`app.bundle.js`, `lessons.bundle.js`) so that older browsers can run it.
