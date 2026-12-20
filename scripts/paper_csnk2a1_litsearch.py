"""Per-variant Europe PMC literature sweep behind the paper's negative claim.

usage: python3 scripts/paper_csnk2a1_litsearch.py [outfile.json]

For every ClinVar P/LP missense protein change in data/csnk2a1-unmeasured.json,
search Europe PMC full text for the variant in one-letter and three-letter
notation together with gene and protein synonyms, and record every hit.  The
triage of those hits (review, case report, unrelated protein, or a genuine
functional measurement) is done by hand and is reported in the paper; this
script produces the hit list that triage is applied to.
"""
import json
import re
import sys
import time
import urllib.parse
import urllib.request

API = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?"
THREE = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln",
         "E": "Glu", "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys",
         "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
         "Y": "Tyr", "V": "Val"}
CONTEXT = '(CSNK2A1 OR CK2alpha OR "CK2 alpha" OR "protein kinase CK2")'


def search(term):
    url = API + urllib.parse.urlencode(
        {"query": term, "format": "json", "pageSize": "50", "resultType": "lite"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=90) as resp:
                return json.load(resp)
        except Exception:
            time.sleep(2 * (attempt + 1))
    return None


def main(snapshot, outfile):
    data = json.load(open(snapshot, encoding="utf8"))
    variants = [v for v in data["accessions_by_variant"] if not v.endswith("*")]
    variants.sort(key=lambda v: int(re.search(r"\d+", v).group()))
    out = {}
    for variant in variants:
        ref, pos, alt = re.match(r"([A-Z])(\d+)([A-Z])", variant).groups()
        spellings = [variant, THREE[ref] + pos + THREE[alt]]
        hits = {}
        for spelling in spellings:
            result = search('%s AND "%s"' % (CONTEXT, spelling))
            if result is None:
                hits.setdefault("_errors", []).append(spelling)
                continue
            for r in result["resultList"]["result"]:
                hits[r.get("id")] = {
                    "pmid": r.get("pmid"), "year": r.get("pubYear"),
                    "journal": r.get("journalTitle"), "title": r.get("title"),
                    "matched_spelling": spelling}
            time.sleep(0.25)
        out[variant] = hits
        print(variant, len(hits), "hits")
    json.dump(out, open(outfile, "w", encoding="utf8"), indent=1, sort_keys=True)
    print("wrote", outfile)


if __name__ == "__main__":
    main("data/csnk2a1-unmeasured.json",
         sys.argv[1] if len(sys.argv) > 1 else "data/csnk2a1-litsearch.json")
