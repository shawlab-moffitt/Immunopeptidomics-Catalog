# Immunopeptidomics-Catalog

A searchable catalog of public mass-spectrometry immunopeptidomics datasets — HLA/MHC
class I and II ligandomes deposited in the ProteomeXchange partner repositories — with
the material they came from, how the HLA was enriched, and what disease context they
cover.

**Live page: https://shawlab-moffitt.github.io/Immunopeptidomics-Catalog/**

The page ships with a snapshot of **628 datasets** and can also rebuild the table live
from the repositories in your browser.

## What is in the snapshot

| | |
|---|---|
| Datasets | 628 (PRIDE 517, MassIVE 77, jPOST 21, iProX 10, PanoramaPublic 3) |
| Material | 327 involve a cell line, 247 patient tissue, 13 xenograft/PDX, 5 organoid, 49 animal |
| Disease context | 378 cancer, 95 autoimmune/inflammatory, 93 infection or vaccine |
| Oncogenic virus | 19 datasets (HPV, EBV, HBV, HCV, KSHV, MCPyV, HTLV-1) |
| Enrichment method parsed | 302 of 628 |

## Columns worth explaining

**`material`** — cell line, patient tissue, xenograft / PDX, organoid or animal tissue.
A dataset can carry more than one label, because many studies profile cell lines
alongside patient samples, so these are not a partition: filtering on `cell line` and
on `patient tissue` and adding the two will double-count.

**`sample_basis`** — whether peptides were eluted from cells (`cellular elution`,
369 datasets) or come from a synthetic or in-vitro binding library
(`synthetic / in-vitro library`, 7 datasets). The second kind is real
MHC-peptide MS data but is *not* evidence that a peptide is presented by a cell, which
matters if you are using this catalog to corroborate a target.

**`enrichment_method`** — immunoaffinity purification (IP), mild acid elution (MAE),
soluble HLA (sHLA), MAPPs, mono-allelic lines or recombinant MHC, parsed from the
submission's sample-processing protocol, with the antibody, lysis detergent, peptide
cleanup and input amount where stated.

**`oncogenic_virus` / `oncovirus_transformed_line`** — the first flags a virus studied
as the source of antigen; the second flags datasets that merely used an
EBV-transformed line or HeLa as substrate, which is a different claim.

## Known limits

- **A browser pull cannot reach every repository.** MassIVE blocks cross-origin
  requests and ProteomeCentral times out, so the live pull covers PRIDE only. The
  MassIVE, jPOST and iProX rows in the snapshot come from `build_catalog.py`, which has
  no such restriction. Do not read a browser pull as complete coverage.
- **`unspecified` material means unknown, not absent.** 138 datasets carry no
  evidence either way. PRIDE annotates blood-derived cell lines and primary donor
  material identically (`B cell; Blood`), so blood alone is deliberately not treated as
  evidence of patient material.
- **`Not stated` enrichment is not evidence of no enrichment.** It usually means the
  submission cites a prior paper instead of restating the protocol.
- **W6/32 and HB95 are the same clone** and should be added together. BB7.2 captures
  only HLA-A2, so it is not a like-for-like comparator for pan-class-I work.
- Classification is automated from titles, keywords and protocol text. It is a
  screening aid, not a substitute for reading the submission.

## Rebuilding the catalog

`build_catalog.py` queries PRIDE, ProteomeCentral (PROXI), MassIVE and, optionally,
Europe PMC for accessions cited in immunopeptidomics papers, then applies the same
classification rules the page uses.

```bash
python build_catalog.py --out catalog                 # all sources -> catalog.csv + catalog.json
python build_catalog.py --out catalog --no-epmc       # skip the slow full-text mining
python build_catalog.py --sources pride --xlsx        # one source, also write .xlsx
```

Only the standard library is required; `openpyxl` is needed for `--xlsx`. Writing
`catalog.json` to the repository root is what updates the page's snapshot.

`.github/workflows/refresh-catalog.yml` runs this monthly and commits the result, so
the snapshot does not go stale.

## Data sources

Dataset records come from the ProteomeXchange partner repositories — PRIDE, MassIVE,
jPOST, iProX and Panorama Public — via the PRIDE API, the ProteomeCentral PROXI API and
the MassIVE dataset index, with accessions additionally mined from Europe PMC full
texts. Please cite the original submissions and their papers, not this catalog, when
you use a dataset.

## License

BSD 3-Clause. See [LICENSE](LICENSE).
