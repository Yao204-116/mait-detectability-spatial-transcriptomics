# -*- coding: utf-8 -*-
"""Publish this repository to GitHub, tag v1.0.0, and optionally mint a Zenodo DOI.

Env vars (never written to disk, never printed):
    GITHUB_TOKEN   required; classic PAT with 'repo' + 'delete_repo' not needed,
                   or fine-grained PAT with 'Contents: Read/Write' + 'Metadata: Read'
                   and repository creation permission
    ZENODO_TOKEN   optional; Zenodo personal access token with 'deposit:write'
                   AND 'deposit:actions' (the latter is required to publish)
                   (if omitted, use Zenodo's GitHub integration web authorization)

Usage:
    python publish_repo.py [--repo-name mait-detectability-spatial-transcriptomics]
                           [--private] [--dry-run]
"""
import argparse
import base64
import io
import json
import os
import subprocess
import sys
import urllib.error
import urllib.parse
import urllib.request
import zipfile

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
TAG = "v1.0.0"
UA = "MAIT-detectability-publisher/1.0"


def api(url, method="GET", token=None, payload=None, raw=False, content_type=None):
    headers = {"User-Agent": UA, "Accept": "application/json"}
    if token:
        headers["Authorization"] = "Bearer " + token
    data = None
    if payload is not None:
        if raw:
            data = payload
        else:
            data = json.dumps(payload).encode("utf-8")
            headers["Content-Type"] = "application/json"
    if content_type:
        headers["Content-Type"] = content_type
    req = urllib.request.Request(url, data=data, headers=headers, method=method)
    try:
        with urllib.request.urlopen(req, timeout=120) as r:
            body = r.read()
            return r.status, (body if raw else json.loads(body.decode("utf-8") or "{}"))
    except urllib.error.HTTPError as e:
        return e.code, e.read().decode("utf-8", "replace")


def git(args, token=None, check=True):
    cmd = ["git"]
    if token:
        b64 = base64.b64encode(("x-access-token:" + token).encode()).decode("ascii")
        cmd += ["-c", "http.extraheader=AUTHORIZATION: basic " + b64]
    cmd += args
    r = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True)
    if r.returncode and check:
        raise RuntimeError("git %s failed: %s" % (" ".join(args), r.stderr.strip()[:600]))
    return r.stdout.strip()


def make_zip():
    buf = io.BytesIO()
    root_name = "mait-detectability-spatial-transcriptomics-" + TAG
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        for dp, dns, fns in os.walk(REPO):
            dns[:] = [d for d in dns if d not in (".git", "__pycache__")]
            for fn in sorted(fns):
                if fn.endswith((".pyc", ".log")):
                    continue
                p = os.path.join(dp, fn)
                rel = os.path.relpath(p, REPO).replace("\\", "/")
                z.write(p, root_name + "/" + rel)
    return buf.getvalue()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo-name", default="mait-detectability-spatial-transcriptomics")
    ap.add_argument("--private", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    gh_token = os.environ.get("GITHUB_TOKEN", "").strip()
    zen_token = os.environ.get("ZENODO_TOKEN", "").strip()
    if not gh_token:
        print("ERROR: GITHUB_TOKEN is not set.")
        sys.exit(2)

    st, user = api("https://api.github.com/user", token=gh_token)
    if st != 200:
        print("ERROR: GitHub token invalid (HTTP %s): %s" % (st, str(user)[:300]))
        sys.exit(1)
    owner = user["login"]
    gh_url = "https://github.com/%s/%s" % (owner, args.repo_name)
    print("GitHub account:", owner)

    if args.dry_run:
        print("DRY RUN: would create/publish", gh_url, "tag", TAG,
              "and Zenodo deposit:", bool(zen_token))
        return

    st, resp = api("https://api.github.com/user/repos", "POST", gh_token,
                   {"name": args.repo_name, "private": args.private,
                    "description": "TCR-anchored detectability of rare T-cell subsets in FFPE spatial transcriptomics",
                    "license_template": "mit"})
    if st == 201:
        print("Created GitHub repo:", gh_url)
    elif st == 422 and "already exists" in str(resp).lower():
        print("GitHub repo already exists, reusing:", gh_url)
    elif st == 403:
        # Fine-grained PATs cannot create repositories; reuse one created on the web.
        st2, r2 = api("https://api.github.com/repos/%s/%s" % (owner, args.repo_name), token=gh_token)
        if st2 == 200:
            print("Token lacks repo-creation permission; reusing existing repo:", gh_url)
        else:
            print("ERROR: token cannot create repositories (HTTP 403).")
            print("Fix: create an EMPTY public repository named '%s' on github.com (no README/license), "
                  "then rerun this script; or switch to a classic PAT with 'repo' scope." % args.repo_name)
            sys.exit(1)
    else:
        print("ERROR creating repo (HTTP %s): %s" % (st, str(resp)[:400]))
        sys.exit(1)

    # Local git init / commit / tag
    if not os.path.exists(os.path.join(REPO, ".git")):
        git(["init", "-b", "main"])
        git(["config", "user.name", owner])
        git(["config", "user.email", user.get("email") or (owner + "@users.noreply.github.com")])
    git(["add", "-A"])
    r = git(["status", "--porcelain"])
    if r:
        git(["commit", "-m", "Release v1.0.0: TCR-anchored MAIT detectability analysis code and results"])
        print("Committed local changes")
    else:
        print("Working tree clean")
    git(["remote", "add", "origin", gh_url + ".git"], check=False)
    git(["remote", "set-url", "origin", gh_url + ".git"])
    git(["push", "-u", "origin", "main"], token=gh_token)
    remote_tag = git(["ls-remote", "--tags", "origin", "refs/tags/" + TAG], token=gh_token, check=False)
    if remote_tag:
        print("Tag", TAG, "already exists on remote; keeping it unchanged")
    else:
        git(["tag", TAG])
        git(["push", "origin", TAG], token=gh_token)
        print("Pushed main and tag", TAG)

    if not zen_token:
        print("\n=== NEXT STEP (Zenodo GitHub Integration) ===")
        print("1. Log in to https://zenodo.org with your GitHub account")
        print("2. https://zenodo.org/account/settings/github/ -> Authorize GitHub")
        print("3. Enable repository: %s / %s" % (owner, args.repo_name))
        print("4. Push a new tag (e.g. git tag v1.0.1 && git push origin v1.0.1)")
        print("   or create a GitHub Release -> Zenodo mints a DOI automatically")
        print("5. Send the DOI to the assistant to run fill_doi.py")
        return

    # Direct Zenodo deposit API path (fully automated)
    st, dep = api("https://zenodo.org/api/deposit/depositions", "POST", zen_token, {})
    if st != 201:
        print("ERROR creating Zenodo deposition (HTTP %s): %s" % (st, str(dep)[:400]))
        sys.exit(1)
    dep_id = dep["id"]
    bucket = dep["links"]["bucket"]
    zb = make_zip()
    st, up = api(bucket + "/mait-detectability-" + TAG + ".zip", "PUT", zen_token,
                 zb, raw=True, content_type="application/zip")
    if st not in (200, 201):
        print("ERROR uploading zip to Zenodo (HTTP %s): %s" % (st, str(up)[:400]))
        sys.exit(1)
    meta = {
        "metadata": {
            "title": "TCR-anchored detectability of rare T-cell subsets in FFPE spatial transcriptomics: code and results",
            "upload_type": "software",
            "description": "Reproducible analysis code, results tables/figures, Methods draft, and systematic collision-check reports for a TCR-anchored assessment of MAIT-like cell detectability in CRC FFPE spatial transcriptomics (GSE164522, GSE280312, GSE280313, GSE280315). Raw GEO data are not bundled.",
            "creators": [{"name": "Yao", "affiliation": "Colorectal / intestinal pathology research"}],
            "license": "MIT",
            "version": TAG,
            "keywords": ["spatial transcriptomics", "Visium HD", "MAIT cells", "TCR",
                         "detection limit", "deconvolution", "colorectal cancer", "FFPE"],
            "related_identifiers": [
                {"identifier": gh_url, "relation": "isSupplementTo", "scheme": "url"}
            ]
        }
    }
    st, resp = api("https://zenodo.org/api/deposit/depositions/%d" % dep_id, "PUT", zen_token, meta)
    if st != 200:
        print("ERROR setting Zenodo metadata (HTTP %s): %s" % (st, str(resp)[:400]))
        sys.exit(1)
    st, resp = api("https://zenodo.org/api/deposit/depositions/%d/actions/publish" % dep_id,
                   "POST", zen_token)
    if st != 202:
        print("ERROR publishing Zenodo deposition (HTTP %s): %s" % (st, str(resp)[:400]))
        sys.exit(1)
    doi = resp.get("doi")
    if not doi:
        print("ERROR: Zenodo published but no DOI returned:", str(resp)[:400])
        sys.exit(1)
    print("\nZENODO DOI:", doi)

    # Fill DOI into Data/Code Availability and push the update
    subprocess.run([sys.executable, os.path.join(REPO, "scripts", "python", "fill_doi.py"),
                    doi, gh_url], check=True)
    git(["add", "-A"])
    git(["commit", "-m", "Fill Zenodo DOI %s in Data/Code Availability" % doi])
    git(["push", "origin", "main"], token=gh_token)
    print("Done. DOI filled in docs/Data_Code_Availability.md, Methods_draft.md, framework HTML.")


if __name__ == "__main__":
    main()
