#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
owner="${1:-YZY010418}"
repo="$owner/CPSea2_Display"
if ! gh auth status --hostname github.com >/dev/null 2>&1; then
  echo 'GitHub 尚未登录，请先运行：gh auth login --hostname github.com --web' >&2
  exit 1
fi
login="$(gh api user --jq .login)"
if [[ "$login" != "$owner" ]]; then
  echo "当前登录账号为 $login，目标账号为 $owner。请切换到目标账号后重试。" >&2
  exit 1
fi
node scripts/validate.mjs
node scripts/build.mjs
if [[ ! -d .git ]]; then git init -b main; fi
branch="$(git branch --show-current)"
if [[ "$branch" != 'main' ]]; then
  echo '请先切换到 main 分支，再运行发布脚本。' >&2
  exit 1
fi
if git remote get-url origin >/dev/null 2>&1; then
  origin="$(git remote get-url origin)"
  if [[ "$origin" != "https://github.com/$repo.git" && "$origin" != "git@github.com:$repo.git" ]]; then
    echo "已有不同的 origin：$origin；未作修改。" >&2
    exit 1
  fi
fi
# Probe explicitly: only a real 404 permits repository creation.
probe="$(mktemp)"
trap 'rm -f "$probe"' EXIT
if gh api "repos/$repo" >"$probe" 2>&1; then
  if [[ "$(gh api "repos/$repo" --jq .size)" != '0' ]]; then
    echo "远程仓库 $repo 非空。请检查后使用常规 git push；脚本未覆盖远程内容。" >&2
    exit 1
  fi
elif rg -q 'HTTP 404' "$probe"; then
  gh repo create "$repo" --public --description 'Interactive structural atlas of CPbase, CPcap, and relaxed merged cyclic peptide complexes'
else
  cat "$probe" >&2
  exit 1
fi
git add index.html styles.css app.js assets scripts tests .github .gitignore .nojekyll README.md package.json package-lock.json playwright.config.mjs
if ! git diff --cached --quiet; then git commit -m 'Build CPSea2 interactive structural atlas'; fi
if ! git remote get-url origin >/dev/null 2>&1; then git remote add origin "https://github.com/$repo.git"; fi
gh auth setup-git --hostname github.com
if gh api "repos/$repo/pages" >"$probe" 2>&1; then
  gh api --method PUT "repos/$repo/pages" -f build_type=workflow >/dev/null
elif rg -q 'HTTP 404' "$probe"; then
  gh api --method POST "repos/$repo/pages" -f build_type=workflow >/dev/null
else
  cat "$probe" >&2
  exit 1
fi
git push -u origin main
echo "已推送。查看部署状态：gh run list --repo $repo"
echo "部署成功后的地址：https://$owner.github.io/CPSea2_Display/"
