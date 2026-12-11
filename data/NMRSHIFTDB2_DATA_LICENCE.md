# Licence of data/hose_*.json

`data/hose_1H.json`, `data/hose_13C.json`, `data/hose_19F.json` and `data/hose_31P.json` are derived databases built from nmrshiftdb2 by `tools/build_hose_table.mjs`
(snapshot file `nmrshiftdb2withsignals.sd`, downloaded 2026-12-08 from
https://sourceforge.net/projects/nmrshiftdb2/files/data/).

They are released under the nmrshiftdb2 data licence, the same terms as the source data:
https://nmrshiftdb.nmr.uni-koeln.de/nmrshiftdbhtml/nmrshiftdb2datalicense.txt

Contains information from nmrshiftdb2 (www.nmrshiftdb.org), which is made available under
the licence above.

Please cite: S. Kuhn, N. E. Schlörer, "Facilitating quality control for spectra assignments of
small organic molecules: nmrshiftdb2 – a free in-house NMR database with integrated LIMS for
academic service laboratories", Magn. Reson. Chem. 2015, 53, 582–589.

Each table (HOSE-code key -> median shift, robust SD, count) can be rebuilt with:

    node tools/build_hose_table.mjs nmrshiftdb2withsignals.sd vendor/openchemlib/openchemlib.js data/hose_<N>.json <N>

with <N> = 1H, 13C, 19F or 31P. For 19F each block of 100 neighbouring nmrshiftdb2 IDs gets one vote
(median of batch medians), because one large deposit series is offset by about +13 ppm for ArCF3.

The code in this repository is MIT-licensed (see LICENSE); that licence does not apply to these files.
