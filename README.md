# K3曲面族と保型形式

2026-11-30 / v1.0

**最初に [研究方針](00_research_plan.md) を読む。** 本文の正本は [papers/k3-modular.tex](papers/k3-modular.tex)。提供された11本のTeX資料を、特異点・楕円構造・格子・周期・保型形式の順に整理した、一つの日本語研究ノートである。完成した公表論文ではなく、証明付きの計算、既知結果、条件付きの主張、未解決箇所を分けている。

## 内容とe14との分担

- `E12/E13/E14` の全係数族、正規化、同時Laurent族、二つの係数sliceと不変式環。
- `Z11/Q10` の変形とWeierstrass式、隣接正規形の座標変換とHodge形式、4+1点配置のGIT模型。
- `U⊕2E8(-1)` の対称積模型、`U⊕E8(-1)⊕E7(-1)` の二つの転置模型、Siegel保型形式とClingher–Doran形。
- toric完全交叉の鏡映、判別式12の二パラメータ族、period級数と微分作用素、Q(√3)のHilbert模型、`D10+E6` の模型、判別式21の格子候補。

[e14](https://github.com/uedakazushi/e14) の参照版は [46553b4f](https://github.com/uedakazushi/e14/tree/46553b4fed5f788a04b868dbb749184b1bcd7d66)（2026-11-30 JST確認）。A v0.41＝E6の環、B v0.51＝コンパクト化とstack、C v0.4＝E7の環・加群という分担に従い、必要な定理と仮定を引用する。232生成・69生成などの大規模認証は本整理では再実行していない。一般の `U⊕E7(-1)` 偏極族と、追加の `E8` を持つ3次元Siegel族を区別する。

元資料の有効な計算・証明・候補を本文に統合し、長い係数表は全係数を復元できる公式で、18次交差行列は疎データで保持した。旧稿、欠落図版、個人用sty、旧ノートの取得を再開の前提としない。11本の出典と元資料の著者情報は本文末尾に記している。

## 現在の到達点と未解決点

全係数の座標変換、複数のresultant・判別式、Picard–Fuchs作用素の全係数恒等式、有限行列のSmith形などを厳密計算で検証した。係数sliceの交差は実際の平行移動を含む共通函数体で定義し、粗商とstack、resultantとdiscriminant、双有理変換とinvolution商を区別した。

次の中心課題は、判別式12の族の一般Picard数と原始格子、Hilbert群の全monodromy同定、判別式21のindex 27のglueである。残余resultantの既約性、特殊点の全格子・stabilizer、いくつかの周期写像候補も未完成。生成AIを用いた整理・点検であり、人間による最終確認と全内容の新規性調査は未了である。詳細な証明・検証範囲・具体的な着手は統合ノートの該当節と最終節に置く。

## 組版

必要環境はLuaLaTeX、LuaTeX-ja、latexmk、BibTeX、標準AMS/LaTeXパッケージ、日本語フォント（TeX LiveのHarano Ajiを推奨）。repo直下で実行する。

```sh
latexmk
```

出力は `build/k3-modular.pdf` と `build/k3-modular.synctex.gz`。`.latexmkrc` と `.vscode/` はresearch-hubの設定に基づき、LaTeX Workshopのlatexmkレシピと同じ出力先を使う。PDF・組版中間物はGitに含めない。

**組版確認状況：** 2026-11-30、LuaHBTeX 1.18.0 / latexmk 4.86で36頁のPDFとSyncTeXを生成。LaTeX Workshopのレシピ相当コマンドも正常終了し、全頁の概観と主要な長式・表・文献頁の画像を確認した。未解決参照・引用、Overfull/Underfull、Missing character、BibTeX警告は零。小さい目次の数式フォントRSFSに4.5pt→5ptのサイズ代替警告とその集計警告が残るが、文字欠け・衝突はない。VS Code UI上での操作・SyncTeX往復は未実施。実行環境では欠落していたLuaTeX-ja等とType1 mapを補い、フォントキャッシュを出力先内に配置した。通常のTeX Live環境では上記コマンドを用いる。

## 数式計算の再現

Python 3.12.14、SymPy 1.14.0で確認。repo直下で次を実行する。計算自体にネット接続は不要。

```sh
python -m pip install -r requirements.txt
python scripts/verify_ade.py
python scripts/verify_shiga.py
python scripts/verify_toric.py
```

| コード | 確認する内容 |
|---|---|
| `verify_ade.py` | 三正規形の全係数、同時Laurent族、Fermat模型のresultant、Jacobi基底 |
| `verify_shiga.py` | 隣接正規形の変換、平方完成、resultantの特化、点配置・粗商・重み |
| `verify_toric.py` | 楕円変換、判別式、period係数恒等式、交差行列、Siegel/CDの式 |

三スクリプトとも2026-11-30に実行し、全項目成功。これは形式証明、一般Picard格子、周期写像、全monodromy、e14の全結果の再認証ではない。入力と主張の範囲は各コードの説明および本文を参照。

## 現行資料

| ファイル | 役割 |
|---|---|
| [00_research_plan.md](00_research_plan.md) | 現在の目標・達成基準・次の課題と一般保存原則 |
| [AGENTS.md](AGENTS.md) | 数学的主張、再現、保存、hub更新の実行指示 |
| [papers/k3-modular.tex](papers/k3-modular.tex) | 本文を持つ一つの統合研究ノート・主原稿 |
| [papers/references.bib](papers/references.bib) | 必要な文献と固定版への参照 |
| [scripts](scripts) / [requirements.txt](requirements.txt) | 厳密計算の再現資産 |

正本は本repoの `main`。非公開の範囲を維持し、通常の保存は公表・投稿を意味しない。研究全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。
