# GitHub + Zenodo 发布操作手册（仓库已就绪，待授权凭证）

本地已完成：`git init`、72 文件提交、SHA256 `MANIFEST.tsv` 全匹配、LF 行尾统一、`.gitattributes`、`.gitignore`、`.zenodo.json`、`CITATION.cff`、tag `v1.0.0`、全部路径脱敏、Python/R 语法校验通过。
**唯一缺的是账号凭证**（本机无 `gh`、无 SSH key、无 token）。

## 方案 A：全自动推 GitHub + 生成 Zenodo DOI（推荐，需两个 token）

1. **GitHub Personal Access Token**
   - https://github.com/settings/personal-access-tokens/new （Fine-grained）或 classic PAT
   - **注意**：Fine-grained PAT **不能创建新仓库**（`POST /user/repos` 会返回 403）。两条路任选其一：
     - 先在 github.com/new 网页建一个**空 public 仓库**（不勾 README / license / .gitignore），再给 fine-grained PAT 授权该仓库 `Contents: Read and Write` + `Metadata: Read`；
     - 或直接用 **classic PAT 勾 `repo`**，脚本可自动建仓。

2. **Zenodo Personal Access Token**
   - https://zenodo.org/account/settings/applications/tokens/new
   - scopes 必须勾 **`deposit:write` + `deposit:actions`**（前者建 deposition/上传，后者 publish；只勾 `deposit:write` 会在 publish 时 403）

3. **不要贴进聊天窗口**。在仓库根目录打开 PowerShell，执行下面三行（把两个占位换成刚复制的 token 字符串）；文件会写到与 `MAIT_detectability_repo/` 同级的工作区根目录，不会被 git 跟踪：
   ```powershell
   cd ..
   @'
   GITHUB_TOKEN=<粘贴 GitHub PAT>
   ZENODO_TOKEN=<粘贴 Zenodo token>
   '@ | Set-Content -Encoding utf8 .publish_tokens.env
   ```
   然后回助手一句「token 已写好」，由助手执行并运行完立即删除该文件。

   或自己直接执行：
   ```bash
   export GITHUB_TOKEN="..."
   export ZENODO_TOKEN="..."
   bash scripts/shell/publish_github_zenodo.sh
   ```

脚本会自动：创建 GitHub 仓库 → push `main` 与 `v1.0.0` → 打包仓库 zip（排除 `.git`）→ 创建 Zenodo deposition、上传、写 metadata、publish → 拿真实 DOI → 运行 `fill_doi.py` 把 DOI 填进 `README.md`、`docs/Methods_draft.md`、`docs/TCR_anchored_论文框架与方法学.html`、`docs/投稿推荐与选刊策略.html`、生成 `docs/Data_Code_Availability.md` → 再次 commit & push。

## 方案 B：只给 GitHub token，Zenodo 用网页授权（不需要 Zenodo token）

1. 只写 `GITHUB_TOKEN=...` 到 `.publish_tokens.env`，助手推 GitHub + tag；
2. 姚在浏览器登录 https://zenodo.org → https://zenodo.org/account/settings/github/ → **Authorize GitHub** → 启用 `mait-detectability-spatial-transcriptomics`；
3. 推一个新 tag（如 `v1.0.1`）或在 GitHub 建 Release，Zenodo 自动归档并生成 DOI（几分钟内）；
4. 把 DOI 发给助手，运行：
   ```bash
   python scripts/python/fill_doi.py 10.5281/zenodo.XXXXXXXX https://github.com/OWNER/REPO
   ```

## 校验与回滚

- 先 dry-run 检查 token 与网络：`GITHUB_TOKEN=... python scripts/python/publish_repo.py --dry-run`
- 发布后核验：`curl -s https://zenodo.org/api/records/<record_id> | python -c "import sys,json;print(json.load(sys.stdin)['doi'])"`
- `fill_doi.py` 拒绝写入非 `10.5281/zenodo.<数字>` 的 DOI，绝不生成占位假 DOI。

## 注意（对外公开前自查）

- 仓库内**不含 GEO 原始数据**；`data_index/GEO_INPUTS.tsv` 列出复现所需文件。
- 已完成路径脱敏：全仓库无本机绝对路径或 WorkBuddy 会话路径。
- README 第 7 节与框架 HTML 仍如实标注：Embase/WoS 商业库检索需学校账号补跑。
- **署名待补**：`.zenodo.json` 与 `CITATION.cff` 目前作者只写 `Yao`，正式归档前请补真实姓名与单位（Zenodo 的 deposition 网页表单也可现场改）。
