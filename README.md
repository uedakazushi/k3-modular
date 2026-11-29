# K3曲面族と保型形式

2026-11-30 / v1.5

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
| Fermat型 | 六次被覆・CM−15節点・全十六本のMW基底、次数48のGalois作用、Coxeter–Todd固定格子K₁₂。楕円構造と零切断を保つ幾何群は位数144、算術作用と合わせて1,152。三次deck作用が3-modularityを与え、両群の作用で756最短切断が五軌道に分かれる。一つの追加involutionで全O(K₁₂)（位数78,382,080）を生成 | 「Fermat型族の周期写像と六次被覆構造」「楕円構造の対称性とCoxeter–Todd格子の三次構造」 |
| 判別式12 | 三つの主偏極商、別のNikulin被覆の非Kummer性と全整数格子。元のKummer曲面Yのperiod 2の種数1構造のJacobian Jは、very generalな係数で `NS=U⊕D10(−1)⊕D4(−1)⊕A2(−1)`、全MW=0、`T_J=U(2)⊕〈6〉⊕〈−2〉`。内在的Brauer類 `x²/4 mod Z` が十五個の非零2-torsorから唯一のKummerを選ぶ。同じ仮定で `Y⇢J` の全次数は4n² | 「判別式12の二次元K3族」「Jacobianの整数格子とKummer torsorを選ぶBrauer類」 |
| 判別式21 | 商前後の整数glueとlevel3、対角の `T=U⊕〈14〉`・level7逆周期・7-isogenyのj対。正実Fricke反射を四成分へ持ち上げ、全基底上でN∞の標識を固定し、二変数族の階数4局所系の全monodromyを `Õ⁺(T)≅PSL2(O_Q(√21))⋊〈σ〉` と証明。実構造も共通位相と正の倍率まで比較 | 「level 7の明示的な逆周期写像」「実構造と体積比較による全幾何学的monodromyの決定」 |
| 例外型隣接 | `E7→E6→D5→A4→A3`。H26の係数環の正規化は、重さを忘れるとSegre錐×A²。導手は(a,κ)、導手上の二重被覆は `λ²=g10²+12rg12`。A3の全環と `H26(a=0)=−12rκ²` の一重・二重交差を決定。準引戻し `Ψ272∝J_A3 r¹⁶κ¹⁰` と法線係数 `a/ℓ∝r` がtrialityの尖点を結ぶ | 「もう一つのHeegner因子の正規化はSegre錐になる」「A3へ降りる二つの境界とtrialityの尖点」「A3の判別式と法線係数」 |

Fermat型の格子定理、Kummer判定、格子の一意性、自由な保型形式環、準引戻しの一般定理は指定した一次文献を入力とする。一般の指数16のglueはKumar–Kuwataの既知構成であり、ここではFermat係数の全基底と整数行列を明示する。K₁₂の全群同定にはConway–Sloaneの位数とNebe–Sloaneの明示行列を使う。D12のtorsorと整数Hodge格子の関係はMeinsma–Shinder、very generalなHodge自己準同型環の議論はCattani–Deligne–KaplanのHodge locus定理を入力とする。D12で主偏極を持たないのは構成したアーベル面Aについての主張であり、二つの非Kummer曲面ỸとJの判定とは区別する。

整数Hilbert群にはHauffe–Waschbüsch–Krieg、位数3の不変格子にはGarbagnati–Prieto、周期系の完全性には代数的period mapとmonodromyの既約性を用いる。D21の全monodromyの証明ではnorm-Euclid性を有限の有理数証明書で示し、有限体積性にはBorel–Harish-Chandraを使う。対角のlevel7級数と保型表示はCooper–Guillera–Straub–Zudilin、eta Hauptmodulとj式はMaierの既知結果であり、本族との正規化比較を証明する。例外型の係数周期同定にはClingher–Malmendier–Williams 2026のプレプリント、環と準引戻しにはWang–Williams等の定理を用いる。直接の証明・有限計算・外部入力の境界は本文と文献表に記した。

三つのD12商の選択は `P¹(F₂)`、D21の四glueは有限二次形式の等方直線 `P¹(F₃)` で説明される。D21では、補助格子の四つの上格子とHilbert群が動かす四つの下格子を区別する。後者の作用はA4、前者では選んだTを固定するC3作用。実際の二変数族の全monodromyにはdeterminant −1の反射も入り、十八個の代数類の固定・実構造・等covolumeの包含を用いて全判別核との等号を得る。Frobenius行列が整数であることだけからの推論ではなく、四成分が幾何学的な整数基底であることも主張していない。

次の具体的な課題は、D12では唯一のKummer Brauer類を手掛かりにした三つの種数2曲線と元係数の復元、Fermatでは追加等長αの全MWへの延長や別の楕円構造による幾何化、D21では明示的な整数基底・大域的Hilbert逆周期・周期写像の次数、例外型ではSegre正規化環に対応する算術群と境界の同定である。D12の直接的な底変換が非Kummerとなる障害、D21の有理係数平面からElkies–KumarのK3模型へのdominant有理写像が存在しない障害を保持し、別の対応を探す入口にする。

Fermat点の全K3自己同型群は未分類であり、D12の全直交群の一致から判別核・monodromyの一致は結論していない。D21の全monodromyの決定も大域的逆周期写像やその次数を確定するものではない。Segre環について証明したのは係数環の正規化であり、特定の算術群の全保型形式環との同定は残る。特殊点表の全格子・stabilizer、点配置商の整数係数Picard群、係数商stackと境界周期orbifoldの比較にも未完成の部分がある。新規性の全体調査と人間による最終確認は未了である。

## 組版

必要環境はLuaLaTeX、LuaTeX-ja、latexmk、BibTeX、標準AMS/LaTeXパッケージ、日本語フォント（TeX LiveのHarano Ajiを推奨）。repo直下で実行する。

```sh
latexmk
```

出力は `build/k3-modular.pdf` と `build/k3-modular.synctex.gz`。`.latexmkrc` と `.vscode/` はresearch-hubの設定に基づき、LaTeX Workshopのlatexmkレシピと同じ出力先を使う。PDF・組版中間物はGitに含めない。

**組版確認状況：** 2026-11-30、v1.5をLuaHBTeX 1.18.0 / latexmk 4.86で組版し、136頁のPDFとSyncTeXを生成した。全136頁の概観と主要10頁（33, 34, 59, 60, 93, 95, 125, 127, 128, 129頁）の拡大表示を確認し、数式・表・改頁に問題がないことを確認した。最終passの未解決参照・引用、Overfull/Underfull、Missing character、BibTeX警告は零。目次のRSFSに4.5pt→5ptのサイズ代替警告とその集計警告だけが残る。VS Code UI上での操作とSyncTeX往復は未実施。実行環境ではLuaTeX-ja等とType1 mapを補い、フォントキャッシュを出力先内に配置した。通常のTeX Live環境では上記コマンドを用いる。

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
| `verify_exceptional.py` | Z/Q隣接とHodge形式、判別式の定数・符号、I4/I5の例、E8/E7/D5/A4/A3への根の射影、正規化・導手・準引戻し、triality被覆、A4の偶数部分と安定化群、Segreの小行列式・導手・Hilbert級数、A3のresultant・判別式・κ²交差・法線係数 |
| `verify_fermat.py` | F6とInose商、Hecke節点とCM−15、全十六本の数体上の交点、tetracode・二進glue・全Gram行列、次数48のGalois作用と固定格子、K₁₂の整数基底、幾何群144・混合群1,152、三次deckによる3-modularity、756最短切断の軌道、追加involutionと位数78,382,080の置換群 |
| `verify_d12.py` | 三つのアーベル商の整数H₁/H¹・実乗法・NS/T、別のNikulin被覆の全MW・35候補の選別・全直交群、補助quarticのTate変換とJacobian、period/indexの入力、JのNS/Tと指数2拡大の選別、Brauer類の全16剰余類と15指標、pull/push行列・次数の整数性条件 |
| `verify_d21.py` | 全2187元の有限二次形式と四glue、局所商・可除因子・Hilbert作用、SL₂(O/3)全648元とlevel、周期系・平坦接続・対数解・逆周期、A1/A2、対角の整数交換・対称平方・level7のq正規化とj対、Fricke反射と判別核、基本行列による生成、不変実形式の線形代数、256閉矩形のnorm被覆 |

**計算・参照確認状況：** 2026-11-30にv1.5の四方向の追加分を統合した7本を実行し、全項目が成功した。例外型の追加部分は横断的な消失次数1・3を含む31群の証明書を確認した。TeXの497個のlabelに重複がなく、参照先と43件の引用キーに欠落がない。Fermatの幾何・算術群と3-modularity、D12のJacobian格子・Brauer類・写像次数、D21のFricke持ち上げ・大域標識・全monodromy、例外型のSegre正規化・A3・法線係数は担当を分けたAIによる独立点検も行った。本文の論証と有限証明書の検証を区別し、恒等式・有限データの計算を幾何学的飽和・Hodge locus・解析接続・有限体積性などの形式証明とは扱わない。新規性の全体調査、人間による最終確認、形式証明は未実施。

## 現行資料

| ファイル | 役割 |
|---|---|
| [00_research_plan.md](00_research_plan.md) | 現在の目標・達成基準・次の課題と一般保存原則 |
| [AGENTS.md](AGENTS.md) | 数学的主張、再現、保存、hub更新の実行指示 |
| [papers/k3-modular.tex](papers/k3-modular.tex) | 本文を持つ一つの統合研究ノート・主原稿 |
| [papers/references.bib](papers/references.bib) | 必要な文献と固定版への参照 |
| [scripts](scripts) / [requirements.txt](requirements.txt) | 厳密計算の再現資産 |

正本は本repoの `main`。リポジトリはpublic（2026-11-30確認）。GitHubでの公開と、論文の完成・投稿・受理を区別する。研究全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。
