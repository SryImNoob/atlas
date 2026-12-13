# Atlas

个人多学科知识版图、现代美式风格教材与跨领域双链笔记库。

🌐 **在线阅读**：<https://sryimnoob.github.io/atlas/>

---

## 目录结构

```text
atlas/
├── content/                                # Quartz 5 建站内容目录（原生 Obsidian Markdown）
│   ├── index.md                            # Atlas 全站首页
│   └── math/
│       ├── index.md                        # 数学与优化总入口
│       ├── math-tracker.base               # 原生 Obsidian Bases 进度看板
│       ├── 01-mathematical-analysis/       # 📘 数学分析（ma-）
│       ├── 02-linear-algebra/              # 🧊 线性代数（la-）
│       ├── 03-continuous-optimization/     # 📈 连续优化（co-）
│       ├── 04-discrete-and-combinatorial-optimization/  # 🧩 离散与组合优化（do-）
│       └── 05-probability-and-stochastic-processes/     # 🎲 概率论与随机过程（pr- 预留）
├── templates/                              # Obsidian 笔记模板（发布时自动忽略）
├── quartz.config.yaml                      # Quartz 5 站点配置
└── .github/workflows/deploy.yml            # GitHub Actions 自动构建部署
```

## 同步到本地 Mac Obsidian（iCloud `HanVault`）

为避免 `.git` 与 iCloud 冲突，请将本仓库克隆到普通本地目录，再用 `rsync` 同步纯 Markdown 内容进 iCloud：

```bash
# 首次克隆
mkdir -p ~/Documents/GitSync
git clone https://github.com/SryImNoob/atlas.git ~/Documents/GitSync/atlas

# 增量同步进 iCloud HanVault（自动排除 .git 与系统文件）
rsync -av --exclude='.DS_Store' \
  ~/Documents/GitSync/atlas/content/math/ \
  "$HOME/Library/Mobile Documents/iCloud~md~obsidian/Documents/HanVault/Math/"

rsync -av --exclude='.DS_Store' \
  ~/Documents/GitSync/atlas/templates/ \
  "$HOME/Library/Mobile Documents/iCloud~md~obsidian/Documents/HanVault/templates/"
```
