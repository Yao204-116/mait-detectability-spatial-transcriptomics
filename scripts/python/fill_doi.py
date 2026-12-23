# -*- coding: utf-8 -*-
"""Fill a real GitHub URL / Zenodo DOI into all Data & Code Availability placeholders.

Usage:
    python fill_doi.py <DOI> [GITHUB_URL]

Example:
    python fill_doi.py 10.5281/zenodo.12345678 https://github.com/USER/mait-detectability-spatial-transcriptomics

Never writes placeholder or invented DOIs: requires a DOI starting with 10.5281/zenodo.
"""
import os
import re
import sys

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def sub_file(rel, old, new, must=True):
    p = os.path.join(REPO, rel)
    if not os.path.exists(p):
        if must:
            raise FileNotFoundError(rel)
        return False
    s = open(p, encoding="utf-8").read()
    if old not in s:
        if must:
            raise ValueError("placeholder not found in %s: %s" % (rel, old))
        return False
    open(p, "w", encoding="utf-8").write(s.replace(old, new))
    return True


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(2)
    doi = sys.argv[1].strip()
    gh = sys.argv[2].strip() if len(sys.argv) > 2 else ""
    if not re.match(r"^10\.5281/zenodo\.\d+$", doi):
        raise ValueError("Refusing to write a non-Zenodo or placeholder DOI: %r" % doi)
    doi_url = "https://doi.org/" + doi
    repo_ref = ("%s (archived at %s, %s)" % (gh, doi_url, doi)) if gh else doi_url
    availability_en = (
        "All datasets analysed in this study are publicly available from the Gene Expression Omnibus "
        "under accessions GSE164522, GSE280312, GSE280313, and GSE280315 (SuperSeries GSE280318). "
        "Processed result tables and figures are provided as Supplementary Files. "
        "The reproducible analysis code, a SHA256 file manifest, environment specifications, and "
        "documentation are available at %s (version 1.0.0, MIT license). "
        "No ethical approval was required because only de-identified public data were analysed."
    ) % repo_ref

    # 1. Methods draft + framework HTML: replace both placeholder variants
    sub_file("docs/Methods_draft.md", "[repository URL / DOI]", repo_ref)
    sub_file("docs/Methods_draft.md", "[repository URL]", repo_ref)
    sub_file("docs/TCR_anchored_论文框架与方法学.html", "[repository URL / DOI]",
             '<a href="%s">%s</a>' % (doi_url, repo_ref))
    sub_file("docs/TCR_anchored_论文框架与方法学.html", "[repository URL]", repo_ref)

    # 2. README: flip the "DOI not registered" bullet
    sub_file("README.md",
             "4. **代码仓库 DOI 尚未注册**：如需 Zenodo 归档，在补跑商业库检索后打 tag 并生成 DOI，再写入稿件 Data Availability。",
             "4. **代码仓库已归档**：%s；Data/Code Availability 见 `docs/Data_Code_Availability.md`。" % doi_url,
             must=False)

    # 3. Framework "待补" box: drop the GitHub/Zenodo item
    p = os.path.join(REPO, "docs", "TCR_anchored_论文框架与方法学.html")
    s = open(p, encoding="utf-8").read()
    s = re.sub(r"② <b>可复现代码仓库已整理完毕</b>[^；]*(?=；③ <b>投稿推荐已完成</b>)",
               "② <b>可复现代码仓库已推至 GitHub 并在 Zenodo 归档</b>（%s）" % doi_url, s)
    open(p, "w", encoding="utf-8").write(s)

    # 4. Submission recommendation doc: flip last box
    p = os.path.join(REPO, "docs", "投稿推荐与选刊策略.html")
    s = open(p, encoding="utf-8").read()
    s = s.replace("② 把可复现代码仓库（已整理于 <code>MAIT_detectability_repo/</code>，72 文件含 SHA256 清单，tag <code>v1.0.0</code>）推到 GitHub 并生成 Zenodo DOI，再写入 Data/Code Availability。",
                  "② 代码仓库已推 GitHub 并生成 Zenodo DOI：<code>%s</code>（Data/Code Availability 已填）。" % doi)
    open(p, "w", encoding="utf-8").write(s)

    # 5. Write ready-to-paste Data/Code Availability paragraph
    with open(os.path.join(REPO, "docs", "Data_Code_Availability.md"), "w", encoding="utf-8") as f:
        f.write("# Data and Code Availability (ready to paste)\n\n")
        f.write(availability_en + "\n\n")
        f.write("**Zenodo DOI:** `%s`  \n" % doi)
        f.write("**DOI URL:** %s  \n" % doi_url)
        if gh:
            f.write("**GitHub:** %s  \n" % gh)
        f.write("**Version:** v1.0.0  \n**License:** MIT\n")

    print("FILLED DOI:", doi)
    print("GITHUB:", gh or "(not supplied)")


if __name__ == "__main__":
    main()
