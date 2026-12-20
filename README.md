# Data and code — pathogenic CSNK2A1 variants with no published functional measurement

This repository holds everything needed to reproduce the numbers in the preprint
*Twenty-six pathogenic CSNK2A1 missense variants have no published functional
measurement* (Jonathan Rouwhorst, Reversion Biosciences).

```
scripts/paper_csnk2a1_unmeasured.py   re-derives the comparison from the live ClinVar API
scripts/paper_csnk2a1_litsearch.py    the per-variant Europe PMC sweep behind the negative claim
data/csnk2a1-unmeasured.json          the snapshot used in the paper, with a VCV accession per variant
data/csnk2a1-litsearch.json           every search hit the sweep returned, before hand triage
```

The manuscript and its claim ledger will be added when the preprint is posted.

Run `python3 scripts/paper_csnk2a1_unmeasured.py data/csnk2a1-unmeasured.json`
to rebuild the snapshot. It needs only the Python standard library and network
access to NCBI E-utilities. ClinVar changes continuously, so a later run will not
necessarily reproduce the committed snapshot; the accession list in it records
exactly which records the paper used, on 2026-12-20.

The two sets of measured variants are transcribed by hand from the figures and
tables of the published studies and are written out in the script beside the
source each came from.

Licence: CC BY 4.0 for the data and the manuscript, MIT for the code.
