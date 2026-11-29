# K3曲面族と保型形式

2026-11-30 / v1.4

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
| Fermat型 | 六次被覆・CM−15節点・全十六本のMW基底。次数48のGalois群 `C3⋊SD16` と全整数作用、有理切断の全群 `4I₂`、次数16の中間体上のCoxeter–Todd固定格子K₁₂（最小切断756本） | 「Fermat型族の周期写像と六次被覆構造」「次数48のGalois作用、有理切断、Coxeter–Todd格子」 |
| 判別式12 | 三つの主偏極商と整数実乗法。別のNikulin被覆の全MW・NSと非Kummer性。35候補を選別して `T(Ỹ)=U(4)⊕〈2〉⊕〈−6〉` を確定し、元のT_Xと共通有理空間で全直交群が一致することを証明。元のKummer曲面の別の種数1構造では明示Jacobian・period=index=2・次数4対応を得る | 「判別式12の二次元K3族」「非Kummer被覆の整数超越格子」「補助四次曲線のJacobianと非自明な2-torsor」 |
| 判別式21 | 商前後の整数glueとlevel3。対角の交換から `T=U⊕〈14〉`・Picard数19を確定。周期系の3+1分解、level7のeta逆周期と正規化されたFrobenius比、対角の射影monodromy `Γ0(7)+`、7-isogenyのj対を明示 | 「判別式21：四つの抽象的glueと商曲面による選別」「level 7の明示的な逆周期写像」 |
| 例外型隣接 | `E7→E6→D5→A4` の正規化・判別式・準引戻し。D5の導手と法線係数の二乗、A4の一次因子を比較。A4の非正規なHodge錐は偶数部分を取ると正規化と一致し、粗Proj同型の背後に係数商stackの安定化群の差が残る。D4 trialityも記述 | 「隣接する特異点族」「非正規なHodge錐と正規な粗空間」 |

Fermat型の格子定理、Kummer判定、格子の一意性、自由な保型形式環、準引戻しの一般定理は指定した一次文献を入力とする。一般の指数16のglueはKumar–Kuwataの既知構成であり、ここではFermat係数の全基底と整数行列を明示する。整数Hilbert群にはHauffe–Waschbüsch–Krieg、位数3の不変格子にはGarbagnati–Prieto、周期系の完全性には代数的period mapとmonodromyの既約性を用いる。例外型の係数周期同定にはClingher–Malmendier–Williams 2026のプレプリントも使う。対角のlevel7級数と保型表示はCooper–Guillera–Straub–Zudilin、eta Hauptmodulとj式はMaierの一次資料による既知結果であり、本族との正規化比較を本文で証明する。直接の証明と外部入力の境界は本文に記した。D12で主偏極を持たないのは構成したAについての主張であり、新被覆の非Kummer性とは別に証明する。

三つのD12商の選択は `P¹(F₂)`、D21の四glueは三次元有限二次形式の等方直線 `P¹(F₃)` で説明される。D21では、補助格子の四つの上格子とHilbert群が動かす四つの下格子を区別する。後者の作用はA4、前者では選んだTを固定するC3作用。実際の係数族にはさらにdeterminant −1のA1反射がある。対角では幾何学的な整数格子と射影monodromyを別々に証明して比較した。二変数全体については、Frobenius基底の整数成分の行列だけから幾何学的な整数標識や全monodromyは決まらない。

次はD12の三つの種数2曲線とperiod 2の種数1構造のJacobianの比較、Fermatの算術作用と格子の全対称性、D21の対角Fricke変換の四成分への持ち上げと実・整数標識の比較、A4の交差層とD4 trialityの境界を掘り下げる。D12の直接的な底変換は非Kummerとなり、D21の有理係数平面からElkies–KumarのK3模型へのdominant有理写像も存在しない。この二つの障害を本文に証明付きで保持し、別の対応を探す入口にする。係数族の全monodromy、特殊点表の全格子・stabilizer、点配置商の整数係数Picard群、stackと境界の比較は未完成。新規性の全体調査と人間による最終確認は未了である。

## 組版

必要環境はLuaLaTeX、LuaTeX-ja、latexmk、BibTeX、標準AMS/LaTeXパッケージ、日本語フォント（TeX LiveのHarano Ajiを推奨）。repo直下で実行する。

```sh
latexmk
```

出力は `build/k3-modular.pdf` と `build/k3-modular.synctex.gz`。`.latexmkrc` と `.vscode/` はresearch-hubの設定に基づき、LaTeX Workshopのlatexmkレシピと同じ出力先を使う。PDF・組版中間物はGitに含めない。

**組版確認状況：** 2026-11-30、LuaHBTeX 1.18.0 / latexmk 4.86で120頁のPDFとSyncTeXを生成した。全120頁の概観と追加部分の主要8頁の拡大表示を確認した。未解決参照・引用、Overfull/Underfull、Missing character、BibTeX警告は零。目次のRSFSに4.5pt→5ptのサイズ代替警告とその集計警告だけが残る。VS Code UI上での操作とSyncTeX往復は未実施。実行環境ではLuaTeX-ja等とType1 mapを補い、フォントキャッシュを出力先内に配置した。通常のTeX Live環境では上記コマンドを用いる。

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
| `verify_exceptional.py` | Z/Q隣接とHodge形式、判別式の定数・符号、I4/I5の例、E8/E7/D5/A4への根の射影、正規化・導手、境界次数と準引戻しの多重度、triality被覆、A4の偶数部分と安定化群 |
| `verify_fermat.py` | F6とInose商、周期式、Hecke節点とCM−15の核・類体・Hodge格子、整Φ6部分、全十六本の数体上の交点、tetracode・四つの二進glue、全Gram行列とSmith標準形、次数48のGalois作用と全中間固定格子、Coxeter–Toddへの整数同型と最小切断756本 |
| `verify_d12.py` | K3の2-isogeny、三つのアーベル商の整数H₁/H¹・実乗法・NS/T・Humbert平面、二次曲線模型、別のNikulin被覆、明示半切断、2-descentによる飽和、NSのSmith標準形と非Kummer証明書、全35候補と超越格子の一意選択、全直交群の復元、補助quarticのTate変換・逆変換・微分・involution、Jacobianのtwist・fiber・period/index論証の入力 |
| `verify_d21.py` | 全2187元の有限二次形式と四glue、局所商・可除因子・変形入力、Hilbert作用、SL₂(O/3)全648元とlevel、商前不変格子、二階周期系と平坦接続、対数解・逆周期、A1/A2、境界monodromy、符号変更の偏極、対角の整数交換・3+1分解・対称平方・Wronskian、level7のq正規化とj対 |

四方向の追加分を含む7本の厳密計算を2026-11-30に実行し、全項目成功。TeXの433個のlabelに重複がなく、参照先と40件の引用キーに欠落がない。Fermatの全MW・Galois降下・Coxeter–Todd固定格子、D12の半切断・飽和・整数超越格子・全直交群・quarticのJacobianとperiod/index、D21の周期系・対角の整数格子とlevel7比較、例外型の導手・法線係数・trialityは担当を分けたAIによる独立点検も行った。計算が確認する恒等式・有限データと、Bertini・局所Torelli・幾何学的飽和・周期系の完全性の論証は本文で区別する。新規性の全体調査、人間による最終確認、形式証明は未実施。

## 現行資料

| ファイル | 役割 |
|---|---|
| [00_research_plan.md](00_research_plan.md) | 現在の目標・達成基準・次の課題と一般保存原則 |
| [AGENTS.md](AGENTS.md) | 数学的主張、再現、保存、hub更新の実行指示 |
| [papers/k3-modular.tex](papers/k3-modular.tex) | 本文を持つ一つの統合研究ノート・主原稿 |
| [papers/references.bib](papers/references.bib) | 必要な文献と固定版への参照 |
| [scripts](scripts) / [requirements.txt](requirements.txt) | 厳密計算の再現資産 |

正本は本repoの `main`。リポジトリはpublic（2026-11-30確認）。GitHubでの公開と、論文の完成・投稿・受理を区別する。研究全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。
