# -*- coding: utf-8 -*-
"""Targeted short queries + fixed Europe PMC / OpenAlex (polite pool) collision check."""
import json, time, urllib.parse, urllib.request, os, csv

OUT = r"data\search"

SHORT = {
    "S1_MAIT_spatial": 'MAIT AND ("spatial transcriptomics" OR Visium OR "spatial")',
    "S2_MAIT_CRC": '("mucosal-associated invariant T" OR MAIT OR "TRAV1-2") AND ("colorectal cancer" OR "colorectal" OR CRC)',
    "S3_TRAV12_Visium": '("TRAV1-2" OR "TRAJ33" OR "DSNYQLI") AND (Visium OR "spatial transcriptomics" OR FFPE)',
    "S4_TCR_anchored": '"TCR-anchored" OR ("TCR anchored" AND spatial)',
    "S5_LOD_Visium": '("limit of detection" OR "detection limit" OR detectability) AND (Visium OR "spatial transcriptomics" OR "Visium HD")',
    "S6_rare_spatial_HD": '("rare cell" OR "rare T cell" OR "low-abundance") AND ("Visium HD" OR "spatial transcriptomics") AND (sensitivity OR detection OR deconvolution)',
    "S7_deconv_GT": '(deconvolution AND ("ground truth" OR "spike-in" OR "synthetic mixture" OR "pseudo-spot")) AND (spatial OR Visium)',
    "S8_UCASpatial_RCTD": '(UCASpatial OR RCTD) AND (benchmark OR caution OR pitfall OR "rare" OR colorectal)',
    "S9_MAIT_FFPE": '(MAIT OR "TRAV1-2") AND (FFPE OR "formalin-fixed")',
    "S10_spatial_TCR_FFPE": '("T cell receptor" OR TCR) AND ("spatial transcriptomics" OR Visium) AND FFPE',
}

def get(url, timeout=60):
    req = urllib.request.Request(url, headers={"User-Agent": "collision-check/1.0 (mailto:research@example.org)"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8", "replace"))

def pubmed(q, retmax=200):
    u = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode(
        {"db": "pubmed", "term": q, "retmode": "json", "retmax": retmax, "sort": "relevance"})
    d = get(u)["esearchresult"]
    ids = d["idlist"]; cnt = int(d["count"])
    out = []
    for i in range(0, len(ids), 100):
        su = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode(
            {"db": "pubmed", "id": ",".join(ids[i:i+100]), "retmode": "json"})
        r = get(su)["result"]
        for pmid in ids[i:i+100]:
            x = r.get(pmid, {})
            doi = next((a.get("value","") for a in x.get("articleids",[]) if a.get("idtype")=="doi"), "")
            out.append({"pmid": pmid, "title": x.get("title",""), "journal": x.get("fulljournalname", x.get("source","")),
                        "year": x.get("pubdate","")[:4], "doi": doi, "source_db": "PubMed"})
        time.sleep(0.35)
    return cnt, out

def epmc(q, pagesize=100):
    u = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode(
        {"query": q, "format": "json", "pageSize": pagesize, "resultType": "core"})
    d = get(u)
    out = []
    for r in d.get("resultList", {}).get("result", []):
        out.append({"pmid": r.get("pmid",""), "pmcid": r.get("pmcid",""), "title": r.get("title",""),
                    "journal": r.get("journalTitle",""), "year": r.get("pubYear",""), "doi": r.get("doi",""),
                    "abstract": (r.get("abstractText","") or "")[:1500], "source_db": "EuropePMC"})
    return d.get("hitCount", 0), out

def oa(search, per=50):
    u = "https://api.openalex.org/works?" + urllib.parse.urlencode(
        {"search": search, "per-page": per, "mailto": "research@example.org", "sort": "publication_date:desc"})
    d = get(u)
    out = []
    for r in d.get("results", []):
        loc = (r.get("primary_location") or {}).get("source") or {}
        out.append({"title": r.get("title",""), "journal": loc.get("display_name",""),
                    "year": str(r.get("publication_year","")),
                    "doi": (r.get("doi") or "").replace("https://doi.org/",""),
                    "pmid": ((r.get("ids") or {}).get("pmid") or "").split("/")[-1],
                    "source_db": "OpenAlex"})
    return d.get("meta", {}).get("count", 0), out

allrec = {}
counts = {}
for qname, q in SHORT.items():
    print("===", qname, "===", flush=True)
    for label, fn in [("PubMed", lambda: pubmed(q)), ("EuropePMC", lambda: epmc(q))]:
        try:
            c, recs = fn()
            counts[f"{qname}|{label}"] = c
            print(f"  {label} hits={c} fetched={len(recs)}", flush=True)
            for r in recs:
                r["query"] = qname
                key = r.get("doi") or ("PMID:" + r.get("pmid","")) or ("TITLE:" + r["title"][:80])
                if key in allrec:
                    allrec[key].update({k:v for k,v in r.items() if v})
                    allrec[key]["query"] = allrec[key].get("query","") + ";" + qname
                else:
                    allrec[key] = r
        except Exception as e:
            print(f"  {label} ERROR: {e}", flush=True)
        time.sleep(0.4)

for qname, s in {
    "S1_MAIT_spatial": "MAIT spatial transcriptomics Visium",
    "S2_MAIT_CRC": "MAIT TRAV1-2 colorectal cancer",
    "S3_TRAV12_Visium": "TRAV1-2 FFPE spatial transcriptomics",
    "S4_TCR_anchored": "TCR-anchored spatial transcriptomics rare T cell detectability",
    "S5_LOD_Visium": "limit of detection Visium spatial transcriptomics rare cells",
    "S6_rare_spatial_HD": "rare T cell Visium HD detection sensitivity",
    "S8_UCASpatial_RCTD": "RCTD UCASpatial deconvolution rare population benchmark colorectal",
    "S10_spatial_TCR_FFPE": "TCR spatial transcriptomics FFPE",
}.items():
    try:
        c, recs = oa(s)
        counts[f"{qname}|OpenAlex"] = c
        print(f"  OpenAlex {qname} hits={c} fetched={len(recs)}", flush=True)
        for r in recs:
            r["query"] = qname
            key = r.get("doi") or ("PMID:" + r.get("pmid","")) or ("TITLE:" + r["title"][:80])
            if key in allrec:
                allrec[key].update({k:v for k,v in r.items() if v})
                allrec[key]["query"] = allrec[key].get("query","") + ";" + qname
            else:
                allrec[key] = r
    except Exception as e:
        print(f"  OpenAlex {qname} ERROR: {e}", flush=True)
    time.sleep(1.2)

with open(os.path.join(OUT, "targeted_records.json"), "w", encoding="utf-8") as f:
    json.dump({"counts": counts, "records": list(allrec.values())}, f, ensure_ascii=False, indent=1)
with open(os.path.join(OUT, "targeted_records.csv"), "w", encoding="utf-8-sig", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["title","journal","year","doi","pmid","pmcid","query","source_db","abstract"], extrasaction="ignore")
    w.writeheader()
    for r in allrec.values():
        w.writerow(r)
print("TOTAL UNIQUE TARGETED:", len(allrec), flush=True)
