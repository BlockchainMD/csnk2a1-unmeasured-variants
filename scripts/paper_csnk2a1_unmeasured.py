"""Re-derive the CSNK2A1 unmeasured-variant panel from primary sources.

usage: python3 scripts/paper_csnk2a1_unmeasured.py [outfile.json]

Pulls every ClinVar germline Pathogenic / Likely pathogenic record for CSNK2A1
from NCBI E-utilities, reduces them to distinct protein changes, and subtracts
the published sets of variants whose CK2alpha function has been measured (five
studies; the sets themselves are the module constants below).  Writes a JSON snapshot with the VCV accessions used, so the run is
reproducible and auditable after ClinVar moves on.

Measured sets are transcribed by hand from the primary sources and are the only
hand-entered data here:

  GAST_2026  Table 1 of Gast et al., FEBS J 2026 (PMID 41978434, PMC13628543),
             the 42 variants assayed with the canonical CK2 peptide substrate.
  DOM_2021   Figure 5C (and Figure 4A, "scheme of mutants used in this study")
             of Dominguez et al., Hum Genet 2021 (PMID 33944995); read from the
             CC-BY author preprint, Research Square rs-233118 (DOI
             10.21203/rs.3.rs-233118/v1), because the journal version is
             paywalled.  Figure 5C axis labels print I174M as "Y174M" and P231R
             as "F231R"; both are typographic and are transcribed here as the
             variants named in Figure 4A and in the text.
  HER_2026       Drosophila phenotypes, bioRxiv 2026.
  HASSETT_2024   zebrafish survival and morphology, bioRxiv 2024.
  LOUKIL_2021    MEF centrosomal recruitment and cilia phenotypes, PNAS 2021.

  Each constant carries its own provenance comment at the point of definition.
"""
import datetime
import json
import re
import sys
import time
import urllib.parse
import urllib.request

E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
QUERY = ('CSNK2A1[gene] AND ("clinsig pathogenic"[Properties] OR '
         '"clinsig likely pathogenic"[Properties])')

GAST_2026 = """N16I R21Q E27K Y39C Y39S G46V G48S Y50N E52K V53L V66L L70P L70R
V73E T127M C147Y M153R I174M G177S L178W E180K R191P A193P S194F S194P R195P
R195Q Y196C F197I K198R K198T G199D D214V S217N A223E P231R Q241E E264D E282K
R312Q R312W R333*""".split()

DOM_2021 = """E27K R47G R47Q Y50F S51R V73E R80H I174M D175G R191Q F197I K198R
P231R R312Q R312W""".split()

# Her et al., bioRxiv 2026, doi:10.64898/2026.08.20.746075 — CSNK2A1 variants
# expressed in Drosophila and scored for organismal phenotype (Results):
# R47Q gain of function; R80C and K198R partial loss; Y50C, S51R, D175G, R312W
# strong loss of function.
HER_2026 = "R47Q R80C K198R Y50C S51R D175G R312W".split()

# Hassett et al., bioRxiv 2024, doi:10.1101/2024.01.09.574075 — human CSNK2A1
# mRNA injected into zebrafish embryos, survival and morphology scored at
# 72 hpf.  The Results name D156E, K198R, R47G, Y50C and R191*; the Methods
# print R47Q where the Results print R47G, so both are included.
HASSETT_2024 = "R47G R47Q Y50C D156E K198R R191*".split()

# Loukil et al., PNAS 2021 (PMID 33846249, PMC8072220), Fig. 7 and Methods -
# mouse Csnk2a1 carrying the human OCNDS substitutions R80H, D156H and R191Q,
# stably expressed in wild-type MEFs and scored for centrosomal recruitment,
# cilia frequency and abnormal-cilia percentage; the WT-versus-variant
# comparison on abnormal cilia is significant for all three (D156H P = 0.0334).
# The constructs are mouse protein; these three residues are identical in the
# human and mouse sequences.
LOUKIL_2021 = "R80H D156H R191Q".split()

# the five residues Gast et al. excluded on a stated presumption of complete
# loss of function, quoted in the paper's Methods
PRESUMED = ("Ser51", "Asp156", "Lys158", "Asn161", "Asp175")
PRESUMED_POS = {51, 156, 158, 161, 175}

THREE = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
         "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
         "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
         "Tyr": "Y", "Val": "V", "Ter": "*"}
PROT = re.compile(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter)\)")


def eutils(endpoint, params):
    for attempt in range(5):
        try:
            req = urllib.request.Request(
                E + endpoint, data=urllib.parse.urlencode(params).encode())
            with urllib.request.urlopen(req, timeout=120) as resp:
                return resp.read().decode()
        except Exception:
            time.sleep(3 * (attempt + 1))
    raise SystemExit("E-utilities failed: " + endpoint)


def fetch_records():
    search = json.loads(eutils("esearch.fcgi", {
        "db": "clinvar", "term": QUERY, "retmode": "json", "retmax": "500"}))
    total = int(search["esearchresult"]["count"])
    uids = search["esearchresult"]["idlist"]
    if total > len(uids):
        raise SystemExit(
            "ClinVar returned %d records but only %d were fetched; raise retmax"
            % (total, len(uids)))
    out = []
    for i in range(0, len(uids), 100):
        summary = json.loads(eutils("esummary.fcgi", {
            "db": "clinvar", "id": ",".join(uids[i:i + 100]), "retmode": "json"}))
        for uid, rec in summary.get("result", {}).items():
            if uid == "uids":
                continue
            germline = rec.get("germline_classification") or {}
            if "pathogenic" not in (germline.get("description") or "").lower():
                continue  # the query should prevent this; enforced anyway
            out.append({
                "uid": uid,
                "accession": rec.get("accession"),
                "title": rec.get("title"),
                "variant_type": rec.get("obj_type"),
                "classification": germline.get("description"),
                "review_status": germline.get("review_status"),
                "last_evaluated": germline.get("last_evaluated"),
                "variation_set": [v.get("variation_name")
                                  for v in rec.get("variation_set", [])],
            })
        time.sleep(0.5)
    return out


def protein_changes(record):
    found = set()
    for text in [record["title"]] + record["variation_set"]:
        if not text:
            continue
        for ref, pos, alt in PROT.findall(text):
            if ref in THREE and alt in THREE:
                found.add(THREE[ref] + pos + THREE[alt])
    return found


def position(variant):
    return int(re.search(r"\d+", variant).group())


def order(variants):
    """Deterministic order: residue position, then alphabetically."""
    return sorted(variants, key=lambda v: (position(v), v))


def main(outfile):
    records = fetch_records()
    by_variant = {}
    for rec in records:
        for variant in protein_changes(rec):
            by_variant.setdefault(variant, []).append(rec["accession"])

    clinvar = set(by_variant)
    measured = (set(GAST_2026) | set(DOM_2021) | set(HER_2026)
                | set(HASSETT_2024) | set(LOUKIL_2021))
    missense = {v for v in clinvar if not v.endswith("*")}
    truncating = {v for v in clinvar if v.endswith("*")}
    unmeasured_missense = order(missense - measured)
    unmeasured_truncating = order(truncating - measured)
    presumed = order({v for v in missense if position(v) in PRESUMED_POS})

    result = {
        "query": QUERY,
        "accessed_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "clinvar_records": len(records),
        "clinvar_protein_changes": len(clinvar),
        "clinvar_missense": len(missense),
        "clinvar_truncating": len(truncating),
        "measured_gast_2026": order(GAST_2026),
        "measured_dominguez_2021": order(DOM_2021),
        "measured_her_2026": order(HER_2026),
        "measured_hassett_2024": order(HASSETT_2024),
        "measured_loukil_2021": order(LOUKIL_2021),
        "measured_union": len(measured),
        "measured_in_both_studies": order(set(GAST_2026) & set(DOM_2021)),
        "clinvar_measured": order(clinvar & measured),
        "unmeasured_missense": unmeasured_missense,
        "unmeasured_truncating": unmeasured_truncating,
        "presumption_residues": list(PRESUMED),
        "presumption_variants_in_clinvar": presumed,
        "presumption_variants_measured": order(set(presumed) & measured),
        "presumption_variants_unmeasured": order(set(presumed) - measured),
        "accessions_by_variant": {v: sorted(set(a)) for v, a in sorted(
            by_variant.items(), key=lambda kv: (position(kv[0]), kv[0]))},
        "records": records,
    }
    with open(outfile, "w", encoding="utf8") as fh:
        json.dump(result, fh, indent=1)

    print(f"ClinVar P/LP records: {result['clinvar_records']}")
    print(f"distinct protein changes: {result['clinvar_protein_changes']} "
          f"({result['clinvar_missense']} missense, "
          f"{result['clinvar_truncating']} truncating)")
    print(f"measured anywhere (union of the five studies): {result['measured_union']}; "
          f"of the ClinVar set: {len(result['clinvar_measured'])}")
    print(f"unmeasured missense: {len(unmeasured_missense)}")
    print(f"unmeasured truncating: {len(unmeasured_truncating)}")
    print(f"at the five presumed residues: {len(presumed)} in ClinVar, "
          f"{len(result['presumption_variants_measured'])} measured "
          f"({', '.join(result['presumption_variants_measured'])}), "
          f"{len(result['presumption_variants_unmeasured'])} unmeasured")
    print("wrote", outfile)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "data/csnk2a1-unmeasured.json")
