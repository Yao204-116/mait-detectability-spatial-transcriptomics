# -*- coding: utf-8 -*-
import urllib.request, urllib.parse, json, re, time, xml.etree.ElementTree as ET

PMIDS = ["40473992","42034048","42228574","41509391","42062553","43058086","42709043",
         "42970540","38787371","41648323","43089447","41266321","41526977","40156041",
         "41206963","38060664","42156170","42920446","42486969","43060120","41963343",
         "40796171","43224068","41234880","42552377","42406139"]

def get(url):
    req = urllib.request.Request(url, headers={"User-Agent":"collision-check/1.0"})
    return urllib.request.urlopen(req, timeout=60).read()

u = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urllib.parse.urlencode(
    {"db":"pubmed","id":",".join(PMIDS),"retmode":"xml"})
xml = get(u)
root = ET.fromstring(xml)
out = []
for art in root.findall(".//PubmedArticle"):
    pmid = art.findtext(".//PMID")
    title = "".join(art.find(".//ArticleTitle").itertext()) if art.find(".//ArticleTitle") is not None else ""
    journal = art.findtext(".//Journal/Title") or ""
    year = art.findtext(".//JournalIssue/PubDate/Year") or art.findtext(".//JournalIssue/PubDate/MedlineDate") or ""
    abs_parts = ["".join(x.itertext()) for x in art.findall(".//AbstractText")]
    abstract = " ".join(abs_parts)
    doi = next((x.text for x in art.findall(".//ArticleId") if x.get("IdType")=="doi"), "")
    out.append({"pmid":pmid,"title":title,"journal":journal,"year":year,"doi":doi,"abstract":abstract})
json.dump(out, open(r"data\search\shortlist_abstracts.json","w",encoding="utf-8"), ensure_ascii=False, indent=1)
for r in out:
    print("="*90)
    print(r["pmid"], "|", r["year"], "|", r["journal"], "|", r["doi"])
    print("TITLE:", r["title"])
    print("ABS:", r["abstract"][:1400])
