# -*- coding: utf-8 -*-
"""Systematic collision check for the TCR-anchored MAIT spatial detectability manuscript.
Sources: PubMed (E-utilities), Europe PMC (MEDLINE+PMC full text, Embase-like coverage),
OpenAlex (WoS-indexed journal proxy). Embase/WoS commercial interfaces are NOT directly accessible.
"""
import json, time, urllib.parse, urllib.request, os, csv

OUT = r"data\search"
os.makedirs(OUT, exist_ok=True)

QUERIES = {
    "Q1_detectability": '(("spatial transcriptomics"[All Fields] OR "Visium"[All Fields] OR "spatial gene expression"[All Fields]) AND ("limit of detection"[All Fields] OR "detectability"[All Fields] OR "detection limit"[All Fields] OR "sensitivity"[All Fields] OR "lower limit"[All Fields]) AND ("rare"[All Fields] OR "low-abundance"[All Fields] OR "low abundance"[All Fields] OR "sparse"[All Fields]))',
    "Q2_tcr_spatial": '(("TCR"[All Fields] OR "T-cell receptor"[All Fields] OR "TRAV1-2"[All Fields] OR "TCR-anchored"[All Fields] OR "VDJ"[All Fields]) AND ("spatial transcriptomics"[All Fields] OR "Visium"[All Fields] OR "FFPE"[All Fields]) AND ("colorectal"[All Fields] OR "colon"[All Fields] OR "rectal"[All Fields] OR "MAIT"[All Fields]))',
    "Q3_mait_crc_spatial": '(("MAIT"[All Fields] OR "mucosal-associated invariant T"[All Fields] OR "TRAV1-2"[All Fields]) AND ("colorectal"[All Fields] OR "colonic"[All Fields] OR "CRC"[All Fields]) AND ("spatial transcriptomics"[All Fields] OR "Visium"[All Fields] OR "spatial"[All Fields] OR "FFPE"[All Fields]))',
    "Q4_deconv_rare_bench": '(("deconvolution"[All Fields] OR "RCTD"[All Fields] OR "UCASpatial"[All Fields] OR "cell2location"[All Fields]) AND ("rare cell"[All Fields] OR "rare population"[All Fields] OR "low-frequency"[All Fields] OR "spike-in"[All Fields] OR "synthetic"[All Fields] OR "ground truth"[All Fields]) AND ("spatial transcriptomics"[All Fields] OR "Visium"[All Fields]))',
    "Q5_ffpe_spatial_caution": '(("FFPE"[All Fields] OR "formalin-fixed"[All Fields]) AND ("spatial transcriptomics"[All Fields] OR "Visium"[All Fields]) AND ("pitfall"[All Fields] OR "caution"[All Fields] OR "false positive"[All Fields] OR "artifact"[All Fields] OR "background"[All Fields] OR "benchmark"[All Fields] OR "quality control"[All Fields]))',
    "Q6_spatial_tcr_method": '(("spatial transcriptomics"[All Fields] OR "Visium"[All Fields] OR "Visium HD"[All Fields]) AND ("T cell receptor"[All Fields] OR "TCR sequencing"[All Fields] OR "paired"[All Fields]) AND ("method"[All Fields] OR "pipeline"[All Fields] OR "framework"[All Fields] OR "benchmark"[All Fields]))',
}

def get(url, timeout=45):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (research collision check)"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8", "replace"))

def pubmed(q, retmax=150):
    u = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode(
        {"db": "pubmed", "term": q, "retmode": "json", "retmax": retmax, "sort": "relevance"})
    ids = get(u)["esearchresult"]["idlist"]
    cnt = get(u)["esearchresult"]["count"]
    out = []
    for i in range(0, len(ids), 100):
        chunk = ids[i:i+100]
        su = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode(
            {"db": "pubmed", "id": ",".join(chunk), "retmode": "json"})
        d = get(su)["result"]
        for pmid in chunk:
            r = d.get(pmid, {})
            doi = ""
            for aid in r.get("articleids", []):
                if aid.get("idtype") == "doi":
                    doi = aid.get("value", "")
            out.append({"pmid": pmid, "title": r.get("title", ""), "journal": r.get("fulljournalname", r.get("source", "")),
                        "year": r.get("pubdate", "")[:4], "doi": doi, "source_db": "PubMed"})
        time.sleep(0.35)
    return int(cnt), out

def europepmc(q, pagesize=100):
    # Europe PMC query syntax mirrors PubMed field tags in most cases
    u = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode(
        {"query": q, "format": "json", "pageSize": pagesize, "resultType": "core", "sort": "CITED desc"})
    d = get(u, 60)
    out = []
    for r in d.get("resultList", {}).get("result", []):
        out.append({"pmid": r.get("pmid", ""), "title": r.get("title", ""), "journal": r.get("journalTitle", ""),
                    "year": r.get("pubYear", ""), "doi": r.get("doi", ""), "pmcid": r.get("pmcid", ""),
                    "abstract": (r.get("abstractText", "") or "")[:1200], "source_db": "EuropePMC"})
    return d.get("hitCount", 0), out

def openalex(search, per=50):
    u = "https://api.openalex.org/works?" + urllib.parse.urlencode(
        {"search": search, "per-page": per, "sort": "publication_date:desc"})
    d = get(u, 60)
    out = []
    for r in d.get("results", []):
        loc = (r.get("primary_location") or {}).get("source") or {}
        out.append({"title": r.get("title", ""), "journal": loc.get("display_name", ""),
                    "year": str(r.get("publication_year", "")), "doi": (r.get("doi") or "").replace("https://doi.org/", ""),
                    "pmid": ((r.get("ids") or {}).get("pmid") or "").split("/")[-1],
                    "source_db": "OpenAlex", "type": r.get("type", "")})
    return d.get("meta", {}).get("count", 0), out

allrec = {}
counts = {}
for qname, q in QUERIES.items():
    print("===", qname, "===", flush=True)
    try:
        c, recs = pubmed(q)
        counts[(qname, "PubMed")] = c
        print("  PubMed hits:", c, "fetched:", len(recs), flush=True)
        for r in recs:
            r["query"] = qname
            key = r["doi"] or ("PMID:" + r["pmid"])
            allrec.setdefault(key, {}).update({k: v for k, v in r.items() if v})
    except Exception as e:
        print("  PubMed ERROR:", e, flush=True)
    time.sleep(0.4)
    try:
        c, recs = europepmc(q)
        counts[(qname, "EuropePMC")] = c
        print("  EuropePMC hits:", c, "fetched:", len(recs), flush=True)
        for r in recs:
            r["query"] = qname
            key = r["doi"] or ("PMID:" + r["pmid"]) or ("TITLE:" + r["title"][:80])
            if key in allrec:
                allrec[key].update({k: v for k, v in r.items() if v})
                allrec[key]["query"] = allrec[key].get("query", "") + ";" + qname
            else:
                allrec[key] = r
    except Exception as e:
        print("  EuropePMC ERROR:", e, flush=True)
    time.sleep(0.4)

OA_SEARCHES = {
    "Q1_detectability": "spatial transcriptomics detection limit rare cell sensitivity",
    "Q2_tcr_spatial": "TCR spatial transcriptomics FFPE colorectal MAIT",
    "Q3_mait_crc_spatial": "MAIT cells colorectal cancer spatial transcriptomics",
    "Q4_deconv_rare_bench": "spatial transcriptomics deconvolution rare cell benchmark synthetic spike-in",
    "Q5_ffpe_spatial_caution": "FFPE Visium spatial transcriptomics pitfall background false positive",
    "Q6_spatial_tcr_method": "spatial transcriptomics TCR paired method framework",
}
for qname, s in OA_SEARCHES.items():
    try:
        c, recs = openalex(s)
        counts[(qname, "OpenAlex")] = c
        print("  OpenAlex", qname, "hits:", c, "fetched:", len(recs), flush=True)
        for r in recs:
            r["query"] = qname
            key = r["doi"] or ("PMID:" + r["pmid"]) or ("TITLE:" + r["title"][:80])
            if key in allrec:
                allrec[key].update({k: v for k, v in r.items() if v})
                allrec[key]["query"] = allrec[key].get("query", "") + ";" + qname
            else:
                allrec[key] = r
    except Exception as e:
        print("  OpenAlex ERROR:", e, flush=True)
    time.sleep(0.3)

with open(os.path.join(OUT, "raw_records.json"), "w", encoding="utf-8") as f:
    json.dump({"counts": {f"{k[0]}|{k[1]}": v for k, v in counts.items()}, "records": list(allrec.values())}, f, ensure_ascii=False, indent=1)

keys = ["title", "journal", "year", "doi", "pmid", "pmcid", "query", "source_db", "type", "abstract"]
with open(os.path.join(OUT, "merged_records.csv"), "w", encoding="utf-8-sig", newline="") as f:
    w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
    w.writeheader()
    for r in allrec.values():
        w.writerow(r)
print("TOTAL UNIQUE:", len(allrec), flush=True)
