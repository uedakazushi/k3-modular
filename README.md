# K3曲面族と保型形式

2026-11-30 / v1.2

**最初に [研究方針](00_research_plan.md) を読む。** 本文の正本は [papers/k3-modular.tex](papers/k3-modular.tex)。提供された11本のTeX資料を、特異点・楕円構造・格子・周期・保型形式の順に整理した、一つの日本語研究ノートである。完成した公表論文ではなく、証明付きの計算、既知結果、条件付きの主張、未解決箇所を分けている。

## 内容とe14との分担

- `E12/E13/E14` の全係数族、正規化、同時Laurent族、二つの係数sliceと不変式環。
- `Z11/Q10` の変形とWeierstrass式、隣接正規形の座標変換とHodge形式、4+1点配置のGIT模型。
- `U⊕2E8(-1)` の対称積模型とFermat型の六次被覆、`U⊕E8(-1)⊕E7(-1)` の二つの転置模型、Siegel保型形式とClingher–Doran形。
- toric完全交叉の鏡映、判別式12の二パラメータ族、period級数と微分作用素、Q(√3)のHilbert模型、`D10+E6` の模型、判別式21の商曲面と原始格子。

[e14](https://github.com/uedakazushi/e14) の参照版は [46553b4f](https://github.com/uedakazushi/e14/tree/46553b4fed5f788a04b868dbb749184b1bcd7d66)（2026-11-30 JST確認）。A v0.41＝E6の環、B v0.51＝コンパクト化とstack、C v0.4＝E7の環・加群という分担に従い、必要な定理と仮定を引用する。232生成・69生成などの大規模認証は本整理では再実行していない。一般の `U⊕E7(-1)` 偏極族と、追加の `E8` を持つ3次元Siegel族を区別する。

元資料の有効な計算・証明・候補を本文に統合し、長い係数表は全係数を復元できる公式で、18次交差行列は疎データで保持した。旧稿、欠落図版、個人用sty、旧ノートの取得を再開の前提としない。11本の出典と元資料の著者情報は本文末尾に記している。

## 現在の到達点

**数学的な面白さを最優先に、四つの方向を発展させている。** 詳細な証明、外部定理の入力、未解決箇所は主原稿にまとめる。

| 方向 | 確定した構造 | 本文の入口 |
|---|---|---|
| Fermat型 | `F^(6) → F^(2) → F^(1)` の次数3・2の写像、楕円曲線対の逆周期式、二次Hecke曲線とCM点。Fermat点のPicard数18・MW階数16 | 「Fermat型族の周期写像と六次被覆構造」 |
| 判別式12 | 一般Picard数18・切断の原始性、2-torsion商によるShioda–Inose構造。`T_X=U⊕〈2〉⊕〈−6〉`、対応するAの(1,2)偏極と主偏極の不在 | 「判別式12の二次元K3族」 |
| 判別式21 | 四つの指数27のglueを全列挙し、商と降下超平面の三つの因子類で幾何学的飽和を決定。KS階数2からvery generalのNS・Tを確定 | 「判別式21：四つの抽象的glueと商曲面による選別」 |
| Z11/Q10 | 残余判別式の既約性・三乗分解と厳密な制限 `j*D_Z=−2^−26 H45² D_Q`。`J7|∝J6 H45`、H44の一次法線係数がH45になることにより二つの準引戻しを接続 | 「隣接する特異点族」 |

Fermat型の格子定理、Kummer判定、格子の一意性、自由な保型形式環、準引戻しの一般定理は指定した一次文献を入力とする。Z11/Q10の係数周期同定にはClingher–Malmendier–Williams 2026のプレプリントも用いる。自前の方程式・高さ・glue・変形論の証明と外部入力の境界を本文に記した。D12で主偏極を持たないのは構成したAについての主張であり、商曲面の全Kummer構造を分類したものではない。

次の問いは、(1,2)偏極アーベル面の明示式とisogeny、Fermat点の階数16の切断格子、D21の周期・標識、例外型の隣接とHeegner因子の連鎖である。Hilbert群の全monodromy、残る特殊点表の全格子・stabilizer、点配置商の整数係数Picard群、stackと境界の比較は未完成。新規性の全体調査と人間による最終確認は未了である。

## 組版

必要環境はLuaLaTeX、LuaTeX-ja、latexmk、BibTeX、標準AMS/LaTeXパッケージ、日本語フォント（TeX LiveのHarano Ajiを推奨）。repo直下で実行する。

```sh
latexmk
```

出力は `build/k3-modular.pdf` と `build/k3-modular.synctex.gz`。`.latexmkrc` と `.vscode/` はresearch-hubの設定に基づき、LaTeX Workshopのlatexmkレシピと同じ出力先を使う。PDF・組版中間物はGitに含めない。

**組版確認状況：** 2026-11-30、LuaHBTeX 1.18.0 / latexmk 4.86で61頁のPDFとSyncTeXを生成した。未解決参照・引用、Overfull/Underfull、Missing character、BibTeX警告は零。目次の数式フォントRSFSに4.5pt→5ptのサイズ代替警告とその集計警告が残る。前版の全頁概観・主要頁と、追加した判別式制限・法線係数の主要頁を表示確認した。確認頁に文字の衝突や欠けはない。VS Code UI上での操作とSyncTeX往復は未実施。実行環境では欠落していたLuaTeX-ja等とType1 mapを補い、フォントキャッシュを出力先内に配置した。通常のTeX Live環境では上記コマンドを用いる。

## 数式計算の再現

Python 3.12.14、SymPy 1.14.0で確認。repo直下で次を実行する。計算自体にネット接続は不要。

```sh
python -m pip install -r requirements.txt
python scripts/verify_ade.py
python scripts/verify_shiga.py
python scripts/verify_toric.py
python scripts/verify_exceptional.py
python scripts/verify_fermat.py
python scripts/verify_d12.py
python scripts/verify_d21.py
```

| コード | 確認する内容 |
|---|---|
| `verify_ade.py` | 三正規形の全係数、同時Laurent族、Fermat模型のresultant、Jacobi基底 |
| `verify_shiga.py` | 隣接正規形の変換、平方完成、resultantの特化、点配置・粗商・重み |
| `verify_toric.py` | 楕円変換、判別式、period係数恒等式、交差行列、Siegel/CDの式 |
| `verify_exceptional.py` | Z/Q隣接とHodge形式、判別式制限の定数・符号、I4の例、境界の平方因子なしの例、E8/E7根の射影と準引戻しの多重度 |
| `verify_fermat.py` | F6とInose商、周期式、二次Hecke曲線、交換分岐、CM点・二重点、有限格子計算 |
| `verify_d12.py` | 切断・倍点・2-isogeny、局所fiber、torsion glue、NSとTの判別形式、偏極格子 |
| `verify_d21.py` | 全2187元の有限二次形式と四つのglue、鏡映パラメータ、六局所商、可除因子、49基底集合strata、Jacobianと係数の重み |

統合版の7本の厳密計算を2026-11-30に実行し、全項目成功。追加した判別式制限と法線方向の根の検算も再実行して成功した。計算が確認する恒等式・有限データと、Bertini・局所Torelli・一般Picard数・幾何学的飽和・外部定理を用いる数学的証明は別である。形式証明器による検証、全monodromy、e14の全結果の再認証は行っていない。

## 現行資料

| ファイル | 役割 |
|---|---|
| [00_research_plan.md](00_research_plan.md) | 現在の目標・達成基準・次の課題と一般保存原則 |
| [AGENTS.md](AGENTS.md) | 数学的主張、再現、保存、hub更新の実行指示 |
| [papers/k3-modular.tex](papers/k3-modular.tex) | 本文を持つ一つの統合研究ノート・主原稿 |
| [papers/references.bib](papers/references.bib) | 必要な文献と固定版への参照 |
| [scripts](scripts) / [requirements.txt](requirements.txt) | 厳密計算の再現資産 |

正本は本repoの `main`。非公開の範囲を維持し、通常の保存は公表・投稿を意味しない。研究全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。
