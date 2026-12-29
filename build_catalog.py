#!/usr/bin/env python3
# Copyright (c) 2026, ShawLab
# All rights reserved.
# SPDX-License-Identifier: BSD-3-Clause
"""
build_catalog.py — harvest and classify public MS-based immunopeptidomics datasets.

Queries the ProteomeXchange partner repositories, keeps the submissions that are
immunopeptidomics, and writes a catalog with disease context, oncogenic-virus tier
and HLA-enrichment method per dataset.

Sources
  PRIDE          www.ebi.ac.uk/pride/ws/archive/v3   keyword sweep + sample-processing protocol
  ProteomeCentral proteomecentral.proteomexchange.org PROXI, covers every PX partner
  MassIVE        massive.ucsd.edu/ProteoSAFe          title/description/keyword index
  Europe PMC     www.ebi.ac.uk/europepmc              accession mining of paper full texts

Usage
  python3 build_catalog.py --out catalog                 # all sources, default terms
  python3 build_catalog.py --sources pride --out quick   # one source
  python3 build_catalog.py --no-epmc --xlsx              # skip literature mining, write .xlsx

Writes <out>.csv, <out>.json and, with --xlsx, <out>.xlsx.
Only the standard library is required; openpyxl is needed for --xlsx.
"""

from __future__ import annotations
import argparse, csv, json, re, sys, time, urllib.parse, urllib.request
from collections import Counter

UA = {"User-Agent": "immunopeptidomics-catalog/1.0 (research use)"}
TIMEOUT = 30

# ---------------------------------------------------------------- search terms

PRIDE_TERMS = [
    "immunopeptidomics", "immunopeptidome", "immunopeptidomic", "immunopeptidomes",
    "immunopeptide", "ligandome", "ligandomics", "HLA peptidome", "HLA peptides",
    "HLA ligand", "HLA class I", "HLA class II", "MHC class I", "MHC class II",
    "MHC peptides", "MHC ligand", "MHC-associated peptides", "HLA-bound peptides",
    "HLA-DR", "HLA-DQ", "HLA-DP", "W6/32", "neoantigen", "antigen presentation",
    "eluted ligands", "HLA-E", "HLA-G", "H-2Kb", "I-Ab", "BoLA", "SLA-1",
]
MASSIVE_TERMS = [
    "immunopeptid", "ligandome", "ligandomic", "HLA", "MHC", "histocompatib",
    "leukocyte antigen", "neoantigen", "neoepitope", "peptidome",
    "antigen presentation", "antigen processing", "epitope",
]
EPMC_QUERY = (
    '(TITLE_ABS:(immunopeptidome OR immunopeptidomes OR immunopeptidomics OR '
    'immunopeptidomic OR ligandome OR ligandomes OR ligandomics OR "HLA peptidome" OR '
    '"MHC peptidome" OR "HLA-bound peptides" OR "MHC-bound peptides" OR '
    '"HLA-associated peptides" OR "MHC-associated peptides" OR "HLA ligands" OR '
    '"MHC ligands" OR "peptides eluted from HLA" OR "HLA-presented peptides" OR '
    '"MHC-presented peptides"))'
)

# ------------------------------------------------------------------ inclusion

MHC = (r"(HLA(?:-[ABCEGF]\b|-D[RQP]\w*|\s*class\s*I+|\s*-?\s?I+\b)?|MHC(?:\s*class\s*I+|-?I+\b)?|"
       r"H-?2-?[KDLb]\w*|H2-?[KDLb]\w*|I-A[bdkgq]?\b|BoLA|SLA-\d|DLA-\d|Mamu|Qa-1|MR1\b|CD1\w?\b|"
       r"major histocompatibility)")
PEP = (r"(immunopeptid\w*|ligandom\w*|peptidom\w*|peptide repertoire|bound peptides|"
       r"presented peptides|eluted ligand\w*|associated peptides|peptide ligands|MAPPs|"
       r"immunopeptide\w*|epitopes?|neoantigens?|neoepitopes?|peptides)")
INCLUDE = [
    re.compile(r"immuno-?peptidom", re.I), re.compile(r"ligandom", re.I),
    re.compile(MHC + r"[^.;|]{0,40}" + PEP, re.I), re.compile(PEP + r"[^.;|]{0,40}" + MHC, re.I),
    re.compile(r"\bMAPPs?\b", re.I),
    re.compile(r"(mild acid elution|immunoaffinity purification of (HLA|MHC)|W6/?32)", re.I),
]
CORE = re.compile(
    r"(immuno-?peptidom|ligandom|immunopeptide|(HLA|MHC|H-?2|I-A|BoLA|SLA|DLA)[^.;|]{0,25}"
    r"(peptidom|peptide repertoire|bound peptide|presented peptide|eluted|ligand)|\bMAPPs?\b)", re.I)
EXCLUDE = re.compile(
    r"\b(native (MS|mass spec)|HDX|hydrogen[- ]deuterium|cross-?link|interactome|"
    r"co-?immunoprecipitation|glycoproteom|N-glycopro|ubiquitylom|acetylom|secretom|"
    r"antimicrobial peptide|neuropeptid)\b", re.I)
AFFINITY = re.compile(
    r"W6/?32|BB7\.2|L243|HB-?95|HB-?82|immuno-?(affinity|precip|purif)[^.]{0,120}(HLA|MHC|H-?2|peptide)|"
    r"(HLA|MHC|H-?2)[^.]{0,120}immuno-?(affinity|precip|purif)|mild acid|IVA-?12|Tu-?39|B7/?21|Y-?3|28-14", re.I)
# Synthetic standards and in-vitro binding libraries are MHC-peptide MS data but are NOT
# evidence that a peptide is presented by a cell, so they are flagged, not silently mixed in.
SYNTHETIC = re.compile(
    r"(random peptide librar|synthetic peptide librar|ProteomeTools|reference standard|"
    r"synthesi[sz]ed peptide|peptide standard|in vitro (binding|refold)|refolded (HLA|MHC)|"
    r"recombinant (HLA|MHC)[^.]{0,60}(load|pulse|refold))", re.I)

# ------------------------------------------------------- classification tables

CANCER = (r"\b(cancer|carcinom\w*|tumou?r\w*|neoplas\w*|oncolog\w*|melanom\w*|leukemia|leukaemia|"
          r"lymphom\w*|myelom\w*|glioblastom\w*|glioma|medulloblastom\w*|neuroblastom\w*|sarcom\w*|"
          r"mesotheliom\w*|adenocarcinom\w*|AML\b|CLL\b|CML\b|NSCLC|SCLC|DLBCL|TNBC|PDAC|RCC\b|HCC\b|"
          r"CRC\b|DIPG|ependymom\w*|meningiom\w*|malignan\w*|metasta\w*|neoantigen\w*|neoepitop\w*|"
          r"cancer-testis|tumou?r-associated|immunotherap\w*|checkpoint|xenograft|PDX\b|organoid)\b")
AUTOIMMUNE = (r"\b(autoimmun\w*|autoantigen\w*|autoreactiv\w*|type 1 diabetes|T1D\b|NOD mouse|islet\w*|"
              r"insulin|multiple sclerosis|myelin|MBP\b|EAE\b|rheumatoid arthritis|synovial|psoriasis|"
              r"psoriatic|spondyl\w*|ankylosing|HLA-B27|Beh[cç]et|birdshot|uveitis|celiac|coeliac|gliadin|"
              r"lupus|vitiligo|Crohn|colitis|inflammatory bowel|myasthenia|atherosclero\w*|"
              r"transplant tolerance|alloreactiv\w*|graft|GvHD|hypersensitivity|abacavir|carbamazepine|"
              r"flucloxacillin|allerg\w*|anti-drug antibod\w*|immunogenicity)\b")
PATHOGENS = {
    "HPV": r"\b(HPV-?\d*|papillomavirus|cervical (cancer|carcinoma)|oropharyngeal squamous)\b",
    "EBV": r"\b(EBV|Epstein-?Barr|nasopharyngeal carcinoma)\b",
    "HBV": r"\b(HBV|hepatitis B)\b", "HCV": r"\b(HCV|hepatitis C)\b",
    "KSHV": r"\b(KSHV|HHV-?8|Kaposi)\b",
    "MCPyV": r"\b(MCPyV|Merkel cell (polyomavirus|carcinoma))\b", "HTLV-1": r"\bHTLV\b",
    "SARS-CoV-2": r"\b(SARS-CoV-2|SARS2|COVID|Omicron|coronavirus)\b",
    "influenza": r"\b(influenza|IAV\b|hemagglutinin|H1N1)\b", "HIV-1": r"\bHIV\b",
    "HCMV": r"\b(HCMV|CMV|cytomegalovirus)\b", "vaccinia": r"\bvaccinia\b",
    "AAV": r"\b(AAV\d?|adeno-?associated)\b", "M. tuberculosis": r"\b(Mycobacterium|tuberculosis|BCG)\b",
    "Listeria": r"\bListeria\b", "Salmonella": r"\bSalmonella\b", "Brucella": r"\bBrucella\b",
    "B. pertussis": r"\b(Bordetella|pertussis)\b", "Plasmodium": r"\b(Plasmodium|malaria)\b",
    "Leishmania": r"\bLeishmani\w*\b", "microbiome-derived": r"\b(microbio\w*|microbiota|commensal)\b",
}
ONCOGENIC = {"HPV", "EBV", "HBV", "HCV", "KSHV", "MCPyV", "HTLV-1"}
ONCOVIRUS_LINE = re.compile(
    r"(EBV-?transformed|EBV-?immortali|lymphoblastoid|B-?LCL|\bLCL\b|\bC1R\b|\bRaji\b|721\.221|"
    r"\bJY\b|HeLa|CaSki|SiHa|papillomavirus-related)", re.I)

ANTIBODIES = [
    (r"W6/?32", "W6/32 (pan-class I)"), (r"BB7\.?2", "BB7.2 (HLA-A2)"), (r"\bL243\b", "L243 (HLA-DR)"),
    (r"T[uü]-?39", "Tue39 (pan-class II)"), (r"HB-?95", "HB95 (=W6/32)"), (r"HB-?145", "HB145"),
    (r"IVA-?12", "IVA-12 (pan-class II)"), (r"\bB1\.23\.2\b", "B1.23.2 (HLA-B/C)"),
    (r"\bDT9\b", "DT9 (HLA-C)"), (r"\b3D12\b", "3D12 (HLA-E)"), (r"SPV-?L3", "SPV-L3 (HLA-DQ)"),
    (r"B7/?21", "B7/21 (HLA-DP)"), (r"\bY-?3\b", "Y-3 (H-2Kb)"), (r"\b28-?14-?8\b", "28-14-8 (H-2Db)"),
    (r"M5/114", "M5/114 (I-A/I-E)"), (r"\bY3P\b", "Y3P (I-A)"),
]
METHODS = [
    (r"immunoaffinity|immunoprecipit|immuno-?purif|affinity purif|anti-?HLA.{0,25}(bead|column|resin)", "IP"),
    (r"mild acid|acid elution|citrate.{0,20}elut|\bMAE\b", "MAE"),
    (r"soluble HLA|sHLA|secreted HLA|plasma.{0,30}HLA|serum.{0,30}HLA", "sHLA"),
    (r"\bMAPPs?\b|MHC-?II associated peptide proteomics", "MAPPs"),
    (r"mono-?allelic|single HLA allele|721\.221|C1R|K562.{0,30}transfect", "Mono-allelic"),
    (r"recombinant.{0,20}(HLA|MHC)|refold", "Recombinant"),
]
DETERGENTS = [(r"CHAPS", "CHAPS"), (r"octyl.{0,15}glucopyranosid|n-?octyl", "octyl-glucoside"),
              (r"NP-?40|Nonidet", "NP-40"), (r"Triton", "Triton X-100"), (r"digitonin", "digitonin"),
              (r"deoxycholate", "deoxycholate")]
CLEANUPS = [(r"Sep-?Pak|tC18|C18", "C18 / Sep-Pak"), (r"10\s?kDa|ultrafiltrat|Amicon", "MW cut-off filter"),
            (r"ZipTip", "ZipTip"), (r"SCX|strong cation", "SCX fractionation"),
            (r"basic.{0,10}reversed|high-?pH|bRP", "high-pH fractionation"), (r"FAIMS", "FAIMS")]

XENO = re.compile(r"xenograft|\bPDX\b|PDX-\d|engrafted|NSG mice|NOD[- ]scid|immunodeficient mice|humanized .{0,12}mice", re.I)
ORGANOID = re.compile(r"organoid|tumou?roid|spheroid", re.I)
CELL = re.compile(r"\bcell lines?\b|cultured cells?|\bATCC\b|transfectant|mono-?allelic|immortali[sz]ed|"
                  r"\bJY\b|\bC1R\b|721\.221|\bK562\b|HeLa|THP-?1|Jurkat|\bRaji\b|Daudi|MCF-?7|HEK-?293|"
                  r"\bA375\b|SK-?MEL|U-?87|HCT-?116|\bA549\b|LNCaP|HL-?60|OCI-?AML|\bLCL\b|lymphoblastoid|"
                  r"B-?LCL|Expi293|CHO cells|"
                  r"\bB16\b|\bEL4\b|\bMC38\b|\bCT26\b|\b4T1\b|\bRMA\b|\bEG7\b|\bA20\b|\bP815\b|\bLLC\b|\bMEFs?\b", re.I)
PAT = re.compile(r"\bpatients?\b|primary tumou?rs?|biops|resect|surgical (specimen|sample)|autops|post-?mortem|"
                 r"\bdonors?\b|PBMCs?\b|peripheral blood mononuclear|clinical (sample|specimen|cohort)|"
                 r"\bcohorts?\b|tissue samples?|primary tissue|healthy (tissue|volunteer|donor)|"
                 r"tumou?r tissue|HLA Ligand Atlas|subjects enrolled", re.I)
IN_VIVO = re.compile(r"\bin vivo\b|\bmice\b|\bmouse\b|immuni[sz]ed|infected animals", re.I)
# PRIDE's organismsPart mixes organs with cell types; only anatomical terms are primary-material evidence,
# and blood is too weak on its own because blood-derived cell lines carry the same annotation.
NOT_ORGAN = re.compile(r"(cell|culture|cultured|line)$|^(macrophage|melanocyte|fibroblast|hepatocyte|monocyte|"
                       r"leukocyte|lymphocyte|osteoblast|keratinocyte|neutrophil|erythrocyte|platelet|"
                       r"thymocyte|myoblast|astrocyte|not applicable|n/?a)$", re.I)
WEAK_ORGAN = re.compile(r"^(blood|blood cell|blood plasma|serum|plasma)$", re.I)

def material(title, keywords, tissue, description, protocol, organism):
    """Cell line, patient tissue, xenograft, organoid or animal material — several may apply."""
    text = " || ".join([title, keywords, tissue or "", description, protocol])
    human = bool(re.search(r"homo sapiens|human", organism or "", re.I)) or not (organism or "").strip()
    primary = "patient tissue" if human else "animal tissue"
    labs = []
    if XENO.search(text): labs.append("xenograft / PDX")
    if ORGANOID.search(text): labs.append("organoid")
    parts = [p.strip() for p in (tissue or "").split(";") if p.strip()]
    cell = bool(CELL.search(text)) or any(re.search(r"cell culture|cell line|suspension culture", p, re.I) for p in parts)
    organ = any(p and not NOT_ORGAN.search(p) and not WEAK_ORGAN.match(p) for p in parts)
    if cell: labs.append("cell line")
    if PAT.search(text) or organ: labs.append(primary)
    if not labs and not human and (parts or IN_VIVO.search(text)): labs.append("animal tissue")
    return " + ".join(labs) or "unspecified"

ACCESSION = re.compile(r"\b(PXD\d{6}|MSV\d{9}|JPST\d{6}|IPX\d{7,10}|PASS\d{5})\b")


# ------------------------------------------------------------------- fetching

def get(url: str, tries: int = 3, pause: float = 1.5):
    """GET and parse JSON, retrying on transient failure. Returns None on give-up."""
    for attempt in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=TIMEOUT) as r:
                return json.loads(r.read().decode("utf-8", "replace"))
        except Exception as exc:                      # noqa: BLE001 - report and retry
            if attempt == tries - 1:
                print(f"    ! {type(exc).__name__} on {url[:90]}", file=sys.stderr)
                return None
            time.sleep(pause * (attempt + 1))
    return None


def harvest_pride(terms, verbose=True):
    """PRIDE v3 keyword sweep. Returns {accession: project dict} with full protocols."""
    out = {}
    for term in terms:
        for page in range(15):
            url = ("https://www.ebi.ac.uk/pride/ws/archive/v3/search/projects"
                   f"?keyword={urllib.parse.quote(term)}&pageSize=100&page={page}")
            rows = get(url)
            if not rows:
                break
            for p in rows:
                acc = p.get("accession")
                if acc and acc not in out:
                    out[acc] = p
            if len(rows) < 100:
                break
        if verbose:
            print(f"  PRIDE '{term}': {len(out)} cumulative")
    return out


def harvest_proxi(terms, verbose=True):
    """ProteomeCentral PROXI sweep; covers PRIDE, MassIVE, jPOST, iProX, Panorama."""
    out = {}
    for term in terms:
        for page in range(1, 20):
            url = ("https://proteomecentral.proteomexchange.org/api/proxi/v0.1/datasets"
                   f"?search={urllib.parse.quote(term)}&pageSize=100&pageNumber={page}"
                   "&resultType=compact")
            data = get(url)
            rows = (data or {}).get("datasets") or []
            if not rows:
                break
            new = 0
            for r in rows:
                acc = r[0]
                if acc not in out:
                    out[acc] = {"accession": acc, "title": r[1], "repository": r[2],
                                "organisms": r[3], "instruments": r[6],
                                "publication": re.sub(r"<[^>]+>", "", str(r[7] or "")),
                                "submitter": r[8], "publicationDate": r[9], "keywords": r[10]}
                    new += 1
            if len(rows) < 100 or not new:
                break
        if verbose:
            print(f"  PROXI '{term}': {len(out)} cumulative")
    return out


def harvest_massive(terms, verbose=True):
    """MassIVE index; catches datasets that never received a PXD accession."""
    out = {}
    for field in ("title_input", "description_input", "keywords_input"):
        for term in terms:
            offset = 0
            while offset < 1000:
                q = urllib.parse.quote("#" + json.dumps({field: term}))
                url = (f"https://massive.ucsd.edu/ProteoSAFe/QueryDatasets"
                       f"?pageSize=100&offset={offset}&query={q}")
                data = get(url)
                rows = (data or {}).get("row_data") or []
                if not rows:
                    break
                for r in rows:
                    out.setdefault(r["dataset"], r)
                offset += 100
        if verbose:
            print(f"  MassIVE {field}: {len(out)} cumulative")
    return out


def harvest_epmc(query=EPMC_QUERY, verbose=True):
    """Europe PMC: papers plus the dataset accessions their full texts cite."""
    papers, cursor = [], "*"
    while True:
        url = ("https://www.ebi.ac.uk/europepmc/webservices/rest/search"
               f"?query={urllib.parse.quote(query)}&format=json&resultType=core"
               f"&pageSize=500&cursorMark={urllib.parse.quote(cursor)}")
        data = get(url)
        if not data:
            break
        hits = data.get("resultList", {}).get("result", [])
        papers.extend(hits)
        nxt = data.get("nextCursorMark")
        if not nxt or nxt == cursor or not hits:
            break
        cursor = nxt
        if verbose:
            print(f"  Europe PMC: {len(papers)} papers")
    accessions = Counter()
    for p in papers:
        pmcid = p.get("pmcid")
        if not pmcid:
            continue
        url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=TIMEOUT) as r:
                text = re.sub(r"<[^>]+>", " ", r.read().decode("utf-8", "replace"))
        except Exception:                             # noqa: BLE001 - paper simply unavailable
            continue
        for m in ACCESSION.finditer(text):
            accessions[m.group(1)] += 1
    return papers, accessions


# -------------------------------------------------------------- classification

def _hits(text, table):
    return [name for pattern, name in table if re.search(pattern, text, re.I)]


def is_immunopeptidomics(title, keywords, description, protocol, experiment_types=""):
    head = f"{title} || {keywords}"
    body = f"{head} || {description}"
    if "immunopeptid" in (experiment_types or "").lower():
        return True
    if CORE.search(head):
        return True
    if EXCLUDE.search(head):
        return False
    strong = any(p.search(head) for p in INCLUDE)          # title/keywords: curator-written
    loose = any(p.search(body) for p in INCLUDE)           # description: needs corroboration
    affinity = bool(AFFINITY.search(f"{protocol} {description}"))
    return bool(strong or (loose and affinity and CORE.search(body)))


def sample_basis(protocol, description, title, keywords, enrichment_method, antibody=""):
    """Cell-derived ligandome, or a synthetic / in-vitro peptide library?"""
    text = f"{title} {keywords} {protocol} {description}"
    methods = enrichment_method.split(" + ")
    if antibody.strip() or any(m in methods for m in ("IP", "MAE", "sHLA", "MAPPs")):
        return "cellular elution"
    if SYNTHETIC.search(text):
        return "synthetic / in-vitro library"
    if AFFINITY.search(text):
        return "cellular elution"
    return "unspecified"


def classify_enrichment(protocol, description="", title=""):
    text = f"{protocol} {description} {title}"
    methods = _hits(text, METHODS)
    amount = re.search(
        r"([\d.,]+\s*(?:x\s*10\^?\d+|e\d+|million|billion)?\s*(?:cells|cell pellet))|"
        r"([\d.,]+\s*(?:mg|g)\s*(?:of\s*)?(?:tissue|tumou?r))", text, re.I)
    return {
        "enrichment_method": " + ".join(methods) if methods else
                             ("Not stated" if protocol.strip() else "Protocol not retrievable"),
        "antibody": ", ".join(_hits(text, ANTIBODIES)),
        "lysis_detergent": ", ".join(_hits(text, DETERGENTS)),
        "peptide_cleanup": ", ".join(_hits(text, CLEANUPS)),
        "input_amount": amount.group(0).strip() if amount else "",
        "protocol_snippet": re.sub(r"\s+", " ", protocol)[:240],
    }


def classify_context(title, keywords, disease, tissue, description):
    blob = " || ".join([title, keywords, disease, tissue, description])
    head = " || ".join([title, keywords, disease])
    pathogens = [name for name, pattern in PATHOGENS.items() if re.search(pattern, head, re.I)]
    cancer = bool(re.search(CANCER, blob, re.I))
    autoimmune = bool(re.search(AUTOIMMUNE, blob, re.I))
    onco = [p for p in pathogens if p in ONCOGENIC]
    contexts = [c for c, on in (("cancer", cancer), ("autoimmune/inflammatory", autoimmune),
                                ("infection/vaccine", bool(pathogens))) if on]
    return {
        "cancer": cancer, "autoimmune": autoimmune, "infection": bool(pathogens),
        "pathogens": "; ".join(pathogens),
        "oncogenic_virus": "; ".join(onco),
        "oncovirus_transformed_line": bool(ONCOVIRUS_LINE.search(blob)) and not onco,
        "disease_context": " + ".join(contexts) or "method/basic biology",
    }


def normalise(source, rec):
    """Flatten one repository record into the catalog's common shape."""
    def names(x):
        if isinstance(x, list):
            return "; ".join(str(v.get("name", v.get("value", v))) if isinstance(v, dict) else str(v) for v in x)
        return str(x or "")

    if source == "pride":
        return dict(
            accession=rec.get("accession", ""), repository="PRIDE", title=rec.get("title", "") or "",
            description=rec.get("projectDescription", "") or "", protocol=rec.get("sampleProcessingProtocol", "") or "",
            keywords=names(rec.get("keywords")), organism=names(rec.get("organisms")),
            tissue=names(rec.get("organismsPart")), disease=names(rec.get("diseases")),
            instrument=names(rec.get("instruments")), date=rec.get("publicationDate", "") or "",
            experiment_types=names(rec.get("experimentTypes")), submitter=names(rec.get("labPIs")),
            n_files=len(rec.get("projectFileNames") or []) or "")
    if source == "proxi":
        return dict(
            accession=rec.get("accession", ""), repository=rec.get("repository", "") or "ProteomeXchange",
            title=rec.get("title", "") or "", description="", protocol="",
            keywords=rec.get("keywords", "") or "", organism=rec.get("organisms", "") or "",
            tissue="", disease="", instrument=rec.get("instruments", "") or "",
            date=rec.get("publicationDate", "") or "", experiment_types="",
            submitter=rec.get("submitter", "") or "", n_files="")
    return dict(  # massive
        accession=rec.get("dataset", ""), repository="MassIVE", title=rec.get("title", "") or "",
        description=rec.get("description", "") or "", protocol="",
        keywords=(rec.get("keywords", "") or "").replace("###", "; "),
        organism=(rec.get("species_resolved", "") or "").replace("###", "; "),
        tissue="", disease="", instrument=(rec.get("instrument_resolved", "") or "").replace("###", "; "),
        date=rec.get("created", "") or "", experiment_types="", submitter=rec.get("pi", "") or "",
        n_files=rec.get("file_count", ""), size_gb=rec.get("fileSizeGB", ""), px=rec.get("px", ""))


def build(sources=("pride", "proxi", "massive"), use_epmc=True, verbose=True):
    raw = {}
    if "pride" in sources:
        print("Harvesting PRIDE ...")
        for acc, rec in harvest_pride(PRIDE_TERMS, verbose).items():
            raw[acc] = ("pride", rec)
    if "proxi" in sources:
        print("Harvesting ProteomeCentral ...")
        for acc, rec in harvest_proxi(PRIDE_TERMS[:12], verbose).items():
            raw.setdefault(acc, ("proxi", rec))
    if "massive" in sources:
        print("Harvesting MassIVE ...")
        for acc, rec in harvest_massive(MASSIVE_TERMS, verbose).items():
            key = rec.get("px") or acc
            raw.setdefault(key, ("massive", rec))

    mined = Counter()
    if use_epmc:
        print("Mining Europe PMC full texts for accessions ...")
        _, mined = harvest_epmc(verbose=verbose)
        print(f"  {len(mined)} distinct accessions cited by immunopeptidomics papers")

    catalog = []
    for acc, (source, rec) in raw.items():
        row = normalise(source, rec)
        if not row["accession"]:
            continue
        if not is_immunopeptidomics(row["title"], row["keywords"], row["description"],
                                    row["protocol"], row["experiment_types"]):
            continue
        row.update(classify_enrichment(row["protocol"], row["description"], row["title"]))
        row.update(classify_context(row["title"], row["keywords"], row["disease"],
                                    row["tissue"], row["description"]))
        row["material"] = material(row["title"], row["keywords"], row["tissue"],
                                    row.get("description", ""), row["protocol"], row["organism"])
        row["sample_basis"] = sample_basis(row["protocol"], row["description"], row["title"],
                                           row["keywords"], row["enrichment_method"],
                                           row["antibody"])
        row["cited_by_papers"] = mined.get(row["accession"], 0)
        year = re.search(r"(20\d\d)", str(row["date"]))
        row["year"] = year.group(1) if year else ""
        row["url"] = (f"https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID={row['accession']}"
                      if row["accession"].startswith("PXD")
                      else f"https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession={row['accession']}")
        row.pop("description", None)
        catalog.append(row)

    catalog.sort(key=lambda r: (r["year"] or "0"), reverse=True)
    return catalog


# --------------------------------------------------------------------- output

COLUMNS = ["accession", "repository", "title", "organism", "tissue", "disease", "year",
           "material", "sample_basis", "enrichment_method", "antibody", "lysis_detergent",
           "peptide_cleanup", "input_amount",
           "instrument", "disease_context", "cancer", "autoimmune", "infection", "pathogens",
           "oncogenic_virus", "oncovirus_transformed_line", "n_files", "cited_by_papers",
           "submitter", "keywords", "protocol_snippet", "url"]
CONTROL = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f]")


def write_outputs(catalog, stem, xlsx=False):
    clean = [{k: (CONTROL.sub(" ", v) if isinstance(v, str) else v) for k, v in row.items()}
             for row in catalog]
    with open(f"{stem}.csv", "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, COLUMNS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(clean)
    with open(f"{stem}.json", "w", encoding="utf-8") as fh:
        json.dump(clean, fh, separators=(",", ":"))
    print(f"Wrote {stem}.csv and {stem}.json ({len(clean)} datasets)")

    if xlsx:
        try:
            from openpyxl import Workbook
            from openpyxl.styles import Alignment, Font, PatternFill
            from openpyxl.utils import get_column_letter
        except ImportError:
            print("openpyxl not installed; skipping .xlsx", file=sys.stderr)
            return
        wb = Workbook(); ws = wb.active; ws.title = "Datasets"
        ws.append(COLUMNS)
        for cell in ws[1]:
            cell.font = Font(name="Arial", bold=True, color="FFFFFF")
            cell.fill = PatternFill("solid", fgColor="1F3864")
            cell.alignment = Alignment(vertical="center", wrap_text=True)
        for row in clean:
            ws.append([row.get(c, "") for c in COLUMNS])
        for i, col in enumerate(COLUMNS, 1):
            ws.column_dimensions[get_column_letter(i)].width = 55 if col == "title" else 18
        for row in ws.iter_rows(min_row=2):
            for cell in row:
                cell.font = Font(name="Arial", size=10)
                cell.alignment = Alignment(vertical="top")
        ws.freeze_panes = "A2"
        ws.auto_filter.ref = f"A1:{get_column_letter(len(COLUMNS))}{ws.max_row}"
        wb.save(f"{stem}.xlsx")
        print(f"Wrote {stem}.xlsx")


def summarise(catalog):
    print(f"\n{len(catalog)} datasets")
    for label, key in (("repository", "repository"), ("material", "material"),
                       ("sample basis", "sample_basis"),
                       ("enrichment method", "enrichment_method"),
                       ("disease context", "disease_context")):
        print(f"\nBy {label}:")
        for name, n in Counter(r[key] for r in catalog).most_common(10):
            print(f"  {n:4d}  {name}")
    print(f"\ncell line {sum(1 for r in catalog if 'cell line' in r['material'])} | "
          f"patient tissue {sum(1 for r in catalog if 'patient tissue' in r['material'])} | "
          f"xenograft {sum(1 for r in catalog if 'xenograft' in r['material'])}")
    print(f"cancer {sum(1 for r in catalog if r['cancer'])} | "
          f"autoimmune {sum(1 for r in catalog if r['autoimmune'])} | "
          f"infection {sum(1 for r in catalog if r['infection'])}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="immunopeptidomics_catalog", help="output file stem")
    ap.add_argument("--sources", default="pride,proxi,massive",
                    help="comma-separated: pride, proxi, massive")
    ap.add_argument("--no-epmc", action="store_true", help="skip Europe PMC accession mining (slow)")
    ap.add_argument("--xlsx", action="store_true", help="also write .xlsx (needs openpyxl)")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()

    catalog = build(tuple(s.strip() for s in args.sources.split(",") if s.strip()),
                    use_epmc=not args.no_epmc, verbose=not args.quiet)
    write_outputs(catalog, args.out, xlsx=args.xlsx)
    summarise(catalog)


if __name__ == "__main__":
    main()
