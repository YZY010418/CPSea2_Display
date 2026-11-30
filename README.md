# CPSea2_Display

网站：[CPSea2 Display](https://YZY010418.github.io/CPSea2_Display/) · [部署状态](https://github.com/YZY010418/CPSea2_Display/actions/workflows/pages.yml)

CPSea2 的响应式三维结构展示站点，可部署到 GitHub Pages。纯静态 HTML/CSS/JavaScript；分子渲染使用本地随附的 **3Dmol.js 2.5.5**，浏览结构无需连接 SSH、数据库或第三方 CDN。

## 展示内容

| 模块 | 样例 | 展示方式 |
| --- | --- | --- |
| Previous CPSea | 原 CPSea 的 3 个环肽复合物：头尾环化、二硫键、异肽键 | 受体 cartoon，环肽原子细节 |
| CPbase_AFDB | 3 个受体序列 cluster → 6 个 group → 18 个 complex | Cartoon，按三级关系选择 |
| CPcap | 6 类化学结构 × 3 个构象 | 全原子 ball-and-stick，保留显式氢 |
| CPbase_PDB + CPcap | 6 个已 merge、relax 的复合物 | 受体 cartoon，肽和 cap 原子细节 |

支持鼠标/触屏旋转、滚轮/双指缩放、缩放按钮、重置、自动旋转、全屏、聚焦肽段、构象切换和原始结构下载。CPbase 可分别叠加肽段/受体侧链棒状图，Previous CPSea 和 merged 可叠加受体侧链；切换样例保留显示偏好。桌面与手机采用不同布局；3D 视图接近屏幕时才加载。

官方入口：[CPSea2](https://github.com/YZY010418/CPSea2) · [PepAny](https://github.com/YZY010418/PepAny) · [Hugging Face](https://huggingface.co/datasets/YZY010418/CPSea2) · [CPSea](https://github.com/YZY010418/CPSea)

## 本地预览

需要 Node.js 22 或更新版本。直接预览与构建没有运行时 npm 依赖：

```bash
npm run dev
# http://127.0.0.1:4173
npm run build
# 静态发布目录：dist/
```

请通过 HTTP 访问；双击 `index.html` 的 `file://` 方式无法 fetch 结构文件。

## GitHub Pages 发布

发布目标默认 `YZY010418/CPSea2_Display`。仓库创建和 Pages 启用需要该账号的 GitHub 权限。项目包含自动部署工作流 `.github/workflows/pages.yml`。

```bash
gh auth login --hostname github.com --web
bash scripts/publish-github.sh YZY010418
```

发布脚本会检查当前账号、创建同名 public 仓库（若不存在）、提交并推送项目、将 Pages 构建方式设为 GitHub Actions。它拒绝修改已有非空远程仓库及覆盖不同的本地 origin。

站点地址：`https://YZY010418.github.io/CPSea2_Display/`。后续推送到 `main` 会触发 GitHub Actions `Deploy GitHub Pages` 工作流，自动更新网站。

也可以手动创建名为 `CPSea2_Display` 的 public 仓库，推送本项目，然后在 **Settings → Pages → Source** 选择 **GitHub Actions**。所有资源链接均为相对路径，兼容 GitHub Pages 的项目子路径。

## Logo 下载

沿用网页左上角的双环图案，PNG 分辨率均为 1024 × 1024：

- [白底方形 PNG](assets/branding/cpsea2-logo-qr.png)：可直接作为二维码中央图标。
- [透明底 PNG](assets/branding/cpsea2-logo-transparent.png)：方便排版叠放。
- [透明矢量 SVG](assets/branding/cpsea2-logo-transparent.svg)：可无损缩放。

运行 `node scripts/export-logo.mjs` 可从网页原始 SVG 重新导出，需先 `npm ci` 并安装本机 Google Chrome。

## 数据真实性与层级

- **Cluster**：从已有 `CPbase_AFDB_cluster.tsv` 恢复的受体序列聚类。原始相似性阈值没有恢复，因此没有标注或推测阈值。
- **Group**：同一源结构域中相互重叠的肽窗口集合。原文件名中的 `_clusterN` 是这一层的局部编号。
- **Complex**：一个具体肽窗口及其自身对应的受体残基。导出时使用原始 ligand membership map 裁剪受体，未直接使用整个 group 的受体并集。
- Previous CPSea 来自官方 `CPSea_samples.tar.gz`，每种环化类型选一个肽长接近 12 aa、原子数较少的样例。保留原始 PDB 坐标、氢原子和 `CONECT` 环化键。浏览器渲染时将原有单向连接补为双向邻接，确保完整画出环化键；下载文件不变。原 PDB 的 REMARK 记录 OpenMM 8.2 relax 前后能量；没有为网页重新优化。
- CPbase 保留原第 1 个 cluster；第 2、3 个 cluster 改选肽长 8–20 aa、原始 rBSA 在 0.35–0.60 内的结构，各保留 2 个 group × 3 个 complex。这是为展示筛选的子集，并非随机或统计代表性抽样。固定选择记录在 `source/selection.json`；坐标未经 relax。保留原残基编号、ACE/NME，仅将链名规范为 R/L。
- 页面显示的 BSA 和 rBSA 直接取自原始 CPbase 元数据。`rBSA = BSA / SASA_free`，`BSA = SASA_free − SASA_bound`，针对保留的肽残基计算（排除前体两端残基）。原始无表头元数据行保存在 `source/selected_metadata.tsv`，未在网页重新计算。
- CPcap 从原 SDF 标记 `b_ff_Minimization_Converged=1` 的文件中固定 seed=20261130 抽样；六类为 Amide-A、Disulfide-A、ThioEther-A、Alkene-A、Ester-A、Triazole-A。
- Merged 样例来自真正的 CPbase_PDB + CPcap 流程；已排除名称相近的模型生成目录。覆盖 Alkene-A、Disulfide-A、Ester-A、ThioEther-B、ThioEther-C、Triazole-A，保留原 PDB 和 `CONECT`。
- Relax 日志确认 Schrodinger/OPLS4 成功运行，最多 200 步、梯度阈值 0.05、介电常数 80，固定受体 R、优化配体 L。受体重原子坐标与原始 merge 结果一致，配体坐标确有变化。**批次成功不等于逐结构收敛证书**；页面只标注 relaxed。
- 四个展示模块分别抽样；上方 CPbase/CPcap 结构不一定是下方 merged 样例的直接前体。每个 merged 样例的实际 `baseName`、`ligandId`、`capName` 均记录在元数据中。
- 所有数量描述展示子集，不代表完整数据集规模或统计分布。科学数据沿用上游许可与引用要求，本站未为其另行授权。

完整元数据、SHA256、抽样方式和证据位于 `assets/data/{previous,cpbase,cpcap,merged}.json`。CPbase 的原始 group CIF 和 cluster membership 摘录保存在 `assets/structures/cpbase/source/`。

## 校验与复现

```bash
npm run validate        # 无需安装依赖：坐标、计数、哈希、cluster membership、rBSA、原 CPSea 环化键和 CAP 跨接键
npm ci
npm test                # Playwright，使用本机 Google Chrome，无需安装浏览器
python3 scripts/export_cpbase.py  # 从已随附的源 CIF 重建 CPbase 展示 PDB
```

`tests/site.spec.mjs` 验证 45 个样例的浏览器解析计数、选择器、结构下载、旋转、390 px 手机布局和加载失败提示。测试依赖固定为 Playwright 1.58.2。测试截图写入已忽略的 `test-results/`。

`extract_previous_cpsea.py --archive /path/to/CPSea_samples.tar.gz` 可从已记录 SHA256 的官方归档重建 Previous CPSea 样例。

`extract_merged_samples.py` 和 `extract_cpcap_samples.py` 用于从已授权的 SSH 数据源恢复样例；普通访问者、本地预览和 Pages 发布均不需要 SSH。

渲染库许可及第三方声明位于 `assets/vendor/3Dmol-LICENSE.txt`。3Dmol.js 引用：Rego & Koes, Bioinformatics (2015), [doi:10.1093/bioinformatics/btu829](https://doi.org/10.1093/bioinformatics/btu829)。
