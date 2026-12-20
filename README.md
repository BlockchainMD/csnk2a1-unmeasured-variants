# Data and code — pathogenic CSNK2A1 variants with no published functional measurement

This repository holds everything needed to reproduce the numbers in the preprint
*Twenty-five pathogenic CSNK2A1 missense variants have no published functional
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

The five sets of measured variants (Gast et al. 2026, Dominguez et al. 2021,
Her et al. 2026, Hassett et al. 2024, Loukil et al. 2021) are transcribed by hand
from the figures, tables and Results text of those studies, and are written out
in the script beside the source each came from. They are the only hand-entered
data in this repository.

The count in the title moved from 33 to 25 across three rounds of internal
adversarial review, each time because a published measurement was found. The
review reports and the author's responses sit with the manuscript in the project
repository. A claim ledger recording the source and check date for every number
in the paper is held with the manuscript and is added here when the preprint is
posted.

Licence: CC BY 4.0 for the data and the manuscript, MIT for the code.
