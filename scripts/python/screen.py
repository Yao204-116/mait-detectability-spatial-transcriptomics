# -*- coding: utf-8 -*-
import json, re, os
OUT = r"data\search"
recs = {}
for fn in ["raw_records.json", "targeted_records.json"]:
    d = json.load(open(os.path.join(OUT, fn), encoding="utf-8"))
    for r in d["records"]:
        key = (r.get("doi") or ("PMID:" + r.get("pmid","")) or ("TITLE:" + r.get("title","")[:80])).lower()
        if key in recs:
            recs[key].update({k:v for k,v in r.items() if v})
            recs[key]["query"] = (recs[key].get("query","") + ";" + r.get("query",""))
        else:
            recs[key] = r
print("MERGED UNIQUE:", len(recs))
AXES = {
 "A_MAIT_CRC_spatial": (r"MAIT|mucosal.associated invariant T|TRAV1.?2|TRAJ33", r"colorectal|colon|CRC|intestinal|gut", r"spatial|Visium|FFPE"),
 "B_TCR_anchored_spatial": (r"TCR.anchored|TRAV1.?2|TRAJ33|DSNYQLI|T cell receptor|clonotype", r"spatial transcriptomics|Visium|FFPE|in situ", r"rare|detect|sensitiv|limit|validation|benchmark"),
 "C_LOD_rare_FFPE": (r"limit of detection|detectability|detection limit|sensitivity|lower limit|rare cell|low.abundance", r"spatial transcriptomics|Visium|FFPE", r"rare|immune|T cell|MAIT|benchmark|sparse|background"),
 "D_deconv_pitfall": (r"deconvolution|RCTD|UCASpatial|cell2location", r"pitfall|caution|failure|misestimat|false positive|bias|ground truth|spike.in|synthetic", r"rare|reference|immune|colorectal|FFPE"),
}
for name,(p1,p2,p3) in AXES.items():
    hits = []
    for r in recs.values():
        txt = (r.get("title","") + " " + r.get("abstract",""))
        if re.search(p1,txt,re.I) and re.search(p2,txt,re.I) and re.search(p3,txt,re.I):
            hits.append(r)
    print("\n########", name, len(hits))
    for r in sorted(hits, key=lambda x: (x.get("year","") or ""), reverse=True)[:60]:
        print(f"{r.get('year','')} | {r.get('pmid','')} | {r.get('journal','')[:32]} | {r.get('title','')[:130]} | doi:{r.get('doi','')}")
    json.dump(hits, open(os.path.join(OUT, f"axis_{name}.json"),"w",encoding="utf-8"), ensure_ascii=False, indent=1)
json.dump(list(recs.values()), open(os.path.join(OUT, "all_merged.json"),"w",encoding="utf-8"), ensure_ascii=False, indent=1)
