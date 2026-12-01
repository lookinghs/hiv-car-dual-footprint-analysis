# Git 身份与公开仓库逐步操作指南

本指南面向作者本人操作。需要你本人完成的只有三类事：**设置姓名/邮箱**、**注册或登录 GitHub 与 Zenodo 账号**、**在网页上创建仓库并授权**。其余命令都可以直接复制执行。

目标产出：一个公开代码仓库（GitHub）+ 一个永久 DOI（Zenodo），并把仓库地址、DOI、commit 哈希回填到中英文稿件的数据可用性段落。

本机现状（已核查，2026-12-01 更新）：git 可用；Git 身份已配置为全局 `user.name = Xinchao Liu`、`user.email = xcliu2009@126.com`（写在 `/Users/apple/.gitconfig`，因此第 1 步的 `git config` 命令可跳过）；未安装 gh；工作目录约 45 MB，最大单文件 16 MB（低于 GitHub 单文件 100 MB 上限，可直接入库）；`epitope-analysis` 目录当前尚未初始化为 Git 仓库，从第 2 步开始执行即可。注意该邮箱为 126 邮箱，需确认已绑定 GitHub 账号，否则提交不计入贡献。

---

## 第 0 步：决定用哪种身份邮箱

commit 会永久显示这个名字和邮箱。两种选择：

- **推荐**：用 GitHub 账户绑定的邮箱，或 GitHub 提供的隐私邮箱，格式为 `<GitHub用户ID>+<用户名>@users.noreply.github.com`。可在 GitHub → Settings → Emails → Keep my email addresses private 处查到。
- 若不想暴露个人邮箱，务必用上面的 no-reply 邮箱；不要用假邮箱，否则 commit 不计入贡献且投稿时难以核验。

下面命令中的 `<你的名字>`、`<你的邮箱>`、`<GitHub用户名>` 请替换成真实值。

---

## 第 1 步：配置 git 身份

进入工作目录后执行（**仅本仓库生效**，不影响你其他项目）：

```bash
cd "/Users/apple/WorkBuddy/Vincent's Mac/2026-11-27-12-33-48/epitope-analysis"

git config user.name  "<你的名字>"
git config user.email "<你的邮箱>"

# 核对是否写入成功
git config user.name
git config user.email
```

如果你希望这台电脑上所有仓库都用同一身份，把上面两条命令的 `user.name` / `user.email` 前面加上 `--global` 即可（二选一，不必两个都做）。本指南采用仅本仓库生效的方式，更稳妥。

---

## 第 2 步：初始化仓库并做第一次提交

```bash
cd "/Users/apple/WorkBuddy/Vincent's Mac/2026-11-27-12-33-48/epitope-analysis"

git init
git add .
git commit -m "HIV CAR dual-footprint analysis v1.0"
git tag v1.0

# 记录 commit 哈希，后面回填稿件要用
git rev-parse HEAD
```

说明：

- `.gitignore` 已存在，会排除 `__pycache__`、`*.pyc` 等临时文件，`git add .` 是安全的。
- `git add .` 前可先预览将纳入哪些文件：`git status --short`。
- `git tag v1.0` 打上版本标签；Zenodo 快照与版本号绑定，后续改稿件应升到 `v1.1` 并重新打 tag。
- 最后一条命令输出的一串 40 位十六进制字符就是 commit 哈希，复制备用。

> 也可以直接运行改进后的 `./init_repo.sh`，它会检查身份、完成 init/add/commit/tag 并打印哈希。脚本在身份缺失时会安全退出，不会伪造提交。

---

## 第 3 步：在 GitHub 网页创建空仓库

1. 打开 https://github.com/new 并登录。
2. Repository name 填一个英文小写名，例如 `hiv-car-dual-footprint-analysis`。
3. Description 可填：`Conservation, N-glycosylation and genetic accessibility of CD4i/CD4bs footprints of a dual-target HIV-1 CAR`。
4. 选 **Public**（公开是拿到 DOI 与同行可核验的前提）。
5. **不要**勾选 “Add a README file”、”.gitignore”、”Choose a license”——保持仓库完全空白，否则本地首次推送会被拒绝。
6. 点击 Create repository。
7. 在随后页面复制仓库地址，形如 `https://github.com/<GitHub用户名>/<仓库名>.git`。

---

## 第 4 步：本地关联远端并推送

```bash
cd "/Users/apple/WorkBuddy/Vincent's Mac/2026-11-27-12-33-48/epitope-analysis"

git remote add origin "https://github.com/<GitHub用户名>/<仓库名>.git"

# 若提示 remote origin already exists，先执行：git remote remove origin，再重跑上一行

# 把本地默认分支改名为 main（GitHub 默认分支名）
git branch -M main

git push -u origin main

# 推送版本标签（Zenodo 靠 tag/release 触发快照）
git push origin v1.0
```

推送时会弹出 GitHub 登录窗口或要求输入 Personal Access Token。**网页登录密码已不能用于命令行推送**，需要用 Token：

- 在 GitHub → Settings → Developer settings → Personal access tokens → Tokens (classic) → Generate new token，勾选 `repo` 权限，生成后复制（只显示一次）。
- 在推送 prompting 时把 Token 当作密码粘贴。macOS 可在钥匙串中保存，之后不再提示。
- 若已安装 `gh` 并登录，可用 `gh auth login` 走浏览器授权，免去手动 Token。本机目前未安装 gh，用 Token 方式即可。

推送完成后刷新仓库网页，确认文件都在、且能看到 `v1.0` 标签。

---

## 第 5 步：用 Zenodo 生成永久 DOI（推荐 GitHub 联动）

Zenodo 是 CERN 运营的通用仓储，可给 GitHub 仓库快照分配 DOI，是论文数据可用性段落最常被接受的写法。

1. 打开 https://zenodo.org ，右上角 Login，选择 **GitHub** 登录并授权（授权 Zenodo 读取公开仓库）。
2. 头像 → Settings（或 https://zenodo.org/account/settings/github/）→ 找到 **GitHub** 一栏 → 点击 Connect/同步。
3. 在仓库列表里找到你的仓库，把右侧开关打开（Enable）。可选勾选 “Publish new release”——开启后每次 GitHub 有新 release，Zenodo 自动生成一个新版本并分配 DOI。
4. 回到 GitHub 仓库页 → 右侧 **Releases** → Create a new release → 选择 tag `v1.0` → 填写标题（如 `v1.0 Initial release`）和简短说明 → **Publish release**。
5. 等几分钟回 Zenodo → 头像 → Search/Saved records，应看到一条该仓库的记录，带一个形如 `10.5281/zenodo.XXXXXXX` 的 DOI。
6. 点开该记录，DOI 显示在页面显著位置，复制备用。

**如果 GitHub 访问不畅或不想联动**：走手动路线——Zenodo → New upload → 上传工作区根目录下的 `epitope-analysis_完整包_2026-12-01.zip`（或直接把 `epitope-analysis` 目录打包）→ 填标题、作者、摘要（可粘贴英文摘要）→ Publish。发布后同样得到 DOI。手动路线不需要 git，但以后更新要手动传新版本。

想把 DOI 固定成“指向最新版本”的写法，投稿时用 concept DOI（不含版本号）；要锁定本次分析则用版本 DOI。两者 Zenodo 都会提供。

---

## 第 6 步：把仓库信息回填到稿件

拿到三个值后回填：

| 需要回填的字段 | 来源 |
|---|---|
| 仓库地址 | 第 3 步复制的 GitHub URL |
| DOI | 第 5 步 Zenodo 的 `10.5281/zenodo.xxxxxxx` |
| commit 哈希 | 第 2 步 `git rev-parse HEAD` 的输出 |

**英文稿**（资料库 Manuscript_EN）数据可用性段落末句目前是：

> Before submission, these materials must be deposited in a persistent public repository with a version tag and checksum file, and the four figure files plus the full Fisher effect-size table must be added. The repository URL, DOI and commit hash will be inserted here.

把它替换为一句包含真实信息的句子，例如：

```
Analysis code and data are archived at <GitHub URL> (commit <哈希>), with a persistent DOI <DOI>. Figure files and the full Fisher effect-size table are included in the repository.
```

**中文稿**（本地 `论文_真实数据分析.md`）数据可用性段末句“仓库地址、DOI 与 commit 哈希将在公开仓储完成后补入。”同样替换为真实信息。

改完后建议把中文稿重新上传资料库，保持两端一致。

---

## 第 7 步：可选的美化与校验

- 在 GitHub 仓库 README 顶部加 DOI badge：`[![DOI](https://zenodo.org/badge/DOI/<DOI>.svg)](https://doi.org/<DOI>)`（把 `<DOI>` 换成真实值）。
- 复核校验和未被破坏：`shasum -a 256 -c SHA256SUMS.txt`，应全部显示 OK。
- 确认仓库里包含 4 张图（`manuscript_en/figures/*.svg`）与 `outputs/real/fisher_effect_sizes.csv`——这两项是上一轮补入的，投稿前要在仓库里可见。

---

## 需要作者本人完成、无法代做的事（汇总）

1. 设置 git 姓名与邮箱（第 1 步）——涉及个人身份。
2. GitHub 账号、Zenodo 账号与网页建仓、授权（第 3、5 步）——涉及账号登录。
3. 命令行推送的 Token（第 4 步）——涉及账户凭证。
4. Author contributions 作者贡献声明——你尚未提供，中英文稿均保留占位。

其余本地命令（init / add / commit / tag / remote / push 的本地部分）都可以由我在这台电脑上代跑，只要身份和远端地址给我即可。
