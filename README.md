# K3曲面族と保型形式

2026-12-01 / v2.4

**最初に [研究方針](00_research_plan.md) を読む。** 正本は本repoの `main`。現在の成果を、公表用の独立した日本語LuaLaTeX五稿と一つの現行研究ノートに整理している。主原稿は **[papers/k3-modular.tex](papers/k3-modular.tex)**。公表用原稿の執筆と、著者による最終確認・投稿・受理を区別する。

**当面の最優先目標は、A＝判別式21、B＝Fermat型、C＝Richelot降下の三稿の完成。** 主定理の証明、一次文献との比較、厳密計算の再現、本文の整合と組版を優先する。D12の直接Kummer対応、D21九境界の全域比較、1404fiber類の軌道分類、大域LMHSは後続課題として保持し、三稿公表の前提にはしない。このA/B/Cは `e14` の三稿とは別の呼称である。

## 公表用原稿と現行研究ノート

| 原稿 | 主題と中心結果 |
|---|---|
| [k3-modular.tex](papers/k3-modular.tex) | **判別式21のK3族の整数周期とHilbertモジュラー境界**。全整数monodromy、絶対周期、周期開埋込み、明示quadric、九成分境界とHilbert cusp。主原稿。 |
| [fermat-torsors.tex](papers/fermat-torsors.tex) | **Fermat型K3曲面の楕円構造と算術的torsor**。全MW・Galois作用、1404fiber類、三つのNikulin商、period=index=2と次数16の最小定数体、公開96次多項式の体と48次体への降下。 |
| [richelot-descent.tex](papers/richelot-descent.tex) | **実乗法アーベル面のRichelot商と相対最小定義体**。六偏極・十五核・八次resolvent、一般的な相対最小体定理、自己準同型体の1の冪根による巡回上界、任意の偏極付きfield of moduli、具体的八商と実模型の障害。 |
| [quaternionic-k3.tex](papers/quaternionic-k3.tex) | **判別式12のK3族に現れる四元数乗法と明示Kummer対応**。整数order・周期一様化、種数2曲線、算術的対応・Prym・Kummer模型、全MW・非Kummer商・十四曲線上限。 |
| [exceptional-degenerations.tex](papers/exceptional-degenerations.tex) | **例外型K3曲面の隣接と非正規境界**。正規化・導手、Segre全環、重み付きblowup、中心fiberの整数MHS・Chow群・低次ホモトピー、導手近傍の半安定退化。 |
| [research-notes.tex](papers/research-notes.tex) | **現行研究ノート**。公表稿に含めない比較模型、候補、四Kummer間の写像次数、外部入力、元資料の貢献表示。証明本文は公表稿と重複させない。 |

各公表稿は独立した概要・Introduction・主定理・証明・先行研究比較・未解決課題を持つ。元の統合資料の数学的内容は五稿または研究ノートに保持し、旧稿や過去の会話を再開の前提としない。共通設定は [preamble.tex](papers/common/preamble.tex)、共通文献は [references.bib](papers/references.bib)。著者欄は空欄であり、提供資料の著者情報は研究ノート末尾に保持する。各稿でAI利用と確認状態を開示する。

## 公表前に重点確認する事項

- **Aの全fiberの整数周期。** 平方free判別式とmonodromy整数環による整数比較、PF同定の有限指数性、大域単射性の依存を分けた。Picard跳躍点ではNSの原始閉包と真の超越格子をgluingから記述し、全H²への整数Hodge等長写像の延長とTorelli適用を明示する。追加方向がv²=−2m、div_T(v)=dならNSの判別式は42m/d²。周期像はTの全(−2)鏡を避ける。PF系の正則解層はS全体で階数4で、消去分母K=0はS内では見かけの特異因子である。
- **Bの二つの切断体。** 中心pencilでは各幾何的切断の正確な係数体が16次体Lであり、旧高さ4の32本は16+16の二軌道となる。元の楕円構造の48次最小切断体は、位数12の自己同型による階数上界、十六独立切断、torsion-freeな全階数部分群からの降下、三切断の係数回収で独立に証明する。この48次の判定に全整数基底の飽和や超越格子の判別式は用いない。
- **Fermatの全切断体。** 本稿の `K_MW=Q(∛2,(3+2√3)^(1/4),i)` は次数48。Salami–Shamsi Zargarの掲載版（JTNB 38 (2026), Theorem 1.5）は同じQ(t)上の楕円曲線に96を記載する。Salamiの公開コードの固定commit `d5a55c42a94b8dd37b4921e00948c0a7c05696c4` を直接照合し、最終96次多項式の剰余体を `K_MW(√2)` と同定した。再検証用の有理式証明書は `verify_fermat.py` に収録する。平行移動の逆変換と全切断の半線形降下から、元のQ模型では√2が不要となることを証明する。公開多項式の同定と、掲載Theorem 1.5との最小次数の不一致は区別する。全16基底とこの比較は著者による重点確認対象である。
- **Cの同型類と模型の降下。** 非偏極同型類の固定体M_Aから核体k_Hへの拡大は有限アーベルで、そのGalois群は全単数商 `O_F×/O_A×` に入る。M_Aを含むK上の模型存在は、この指標がμ(F)へ連続にliftすることと同値。実際にK模型がある場合の核体へのGalois群は `imχ/(imχ∩μ(O_A))` である。実乗法例の単数指数2は四次field of moduliと八次最小体の差を説明し、CM例の三次拡大はμ₆/{±1}が測る。任意の偏極付きfield of moduliは `c_A⁻¹(q(μ(F)))` の固定体で、偏極準同型の選択によらない。実乗法ではこれがk_Hであり、四次・八次の差は偏極を忘れることで現れる。各K模型上に全偏極準同型が定義されるので、偏極付き・非偏極の相対定義体の集合は等しい。全Endの基礎体上の定義とEnd⁰が数体である仮定が必要で、四元数乗法へは適用しない。
- **既知結果と貢献。** D21の同符号Hilbert曲面の複素有理性はHirzebruch–Zagierの既知結果で、原本のChapter I, Theorem 2への引用に訂正した。Fermatの格子と一般glue、自己Richelot、保型環の一般定理なども指定一次文献を入力とする。Butler–Elsenhans (2026) の切断体算法、Shimura (1972) のfield of moduliへの非降下、MilneのCM降下定理と1974年訂正、Brescianiの有限自己同型群を持つ構造の枠組みを導入で比較した。Bhargava–Ho–Kumarの一般完全交差と本稿の商族、Elkies–Kumarのfiber格子とパラメータ曲面も区別する。CのH¹分類・H²障害は既知の降下理論の帰結として記述し、本稿の中心を整数order・核安定化群とD12の明示計算に置く。独自に証明した明示式・整数構造と分け、新規性の網羅的確認は未了と明記する。
- **残る幾何学。** D12の元K3商とJacobian Kummerの係数体上の直接対応、D21九境界全体のtoroidal比較、Fermatの1404fiber類の自己同型軌道、例外型の大域半安定模型・整数LMHSは未完成。現在の証明済み部分と区別して各稿の終節へ置く。

詳細な優先順位・着手方法は研究方針を参照する。一般的な降下定理を四元数乗法へ適用せず、中心MHSとLMHS、指定pencilと曲面自体、偏極準同型とtheta線束、Prymと双対を区別する。

## 外部研究との分担

[e14](https://github.com/uedakazushi/e14) の固定入力は [46553b4f](https://github.com/uedakazushi/e14/tree/46553b4fed5f788a04b868dbb749184b1bcd7d66)（2026-11-30 JST確認）。A＝E6環、B＝コンパクト化・stack、C＝E7環・加群という分担に従い、詳細な証明を複製せず研究ノートで定理・仮定・ファイルを明記する。一般の `U⊕E_j(−1)` 偏極族と追加E8を持つHilbert/Siegel族を混同しない。e14の大規模認証は今回再実行していない。

## 組版

必要環境はLuaLaTeX、LuaTeX-ja、latexmk、BibTeX、標準AMS/LaTeXパッケージ、日本語フォント（TeX LiveのHarano Aji）。repo直下から全六稿を組版する。

```sh
latexmk
```

一稿だけなら、例えば次を使う。

```sh
latexmk papers/k3-modular.tex
latexmk papers/richelot-descent.tex
```

出力は `build/<原稿名>.pdf` と同名の `.synctex.gz`。`.latexmkrc` と `.vscode/` はresearch-hubの設定を参考にし、LaTeX Workshopと同じ出力先を使う。PDF・組版中間物・キャッシュはGitで追跡しない。個人用styや外部図版は不要。

**組版状態（2026-12-01 / v2.4）：** LuaHBTeX 1.18.0・latexmk 4.86で現行六稿が正常終了した。D21は60頁、Fermatは57頁、Richelotは32頁、四元数は117頁、例外型は45頁、研究ノートは29頁。最終ログに未解決参照・引用、Overfull/Underfull、欠字はない。Aの22・56頁、Bの5・15・18・19頁、Cの9・10頁、ノートの2–3頁を画像として目視し、追加した命題・証明・数式・模型比較表の配置を確認した。RSFSの4.5ptを5ptへ代替する警告だけが残る。VS Code UI操作・SyncTeX往復は未実施。標準TeX Live以外の実行環境ではLuaTeX-ja・日本語フォントとType1 mapを補う必要がある。

## 厳密計算の再現

Python 3.12.14、SymPy 1.14.0で確認。計算自体にネット接続は不要。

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

Bの48次最小切断体に必要な有限入力だけを確認するには、次を使う。

```sh
python scripts/verify_fermat.py --splitting-field
```

14件の厳密計算で、十六切断の方程式・δ固有値・二つの高さ行列・三生成元の係数回収を確認する。通常実行と同じ関数を使う。幾何学的階数上界・Shioda–Tate・torsion-free・Galois降下は本文の証明であり、この短い実行は整数飽和や公開96次多項式の証明書を含まない。

| コード | 対応する原稿・検証対象 |
|---|---|
| `verify_ade.py` | 研究ノート。全係数・正規化・同時Laurent族・Jacobi基底。 |
| `verify_shiga.py` | 研究ノート・例外型稿。隣接座標変換、resultant、点配置と粗商。 |
| `verify_toric.py` | 研究ノート・四元数稿。楕円変換、period恒等式、交差行列、Siegel模型。 |
| `verify_exceptional.py` | 例外型稿。正規化・導手、根の射影、Segre環とHilbert級数、blowup、cusp、整数MHSの格子計算、局所半安定化。 |
| `verify_fermat.py` | Fermat稿。全基底・交点・glue、Galois作用、Coxeter–Toddと有限配置、1404fiber類、三中間商の全MW・整数T、最小定数体の偶奇証明書、公開96次多項式の体を同定する厳密証明書。 |
| `verify_d12.py` | Richelot稿・四元数稿・研究ノートの四Kummer節。整数H₁・NS・T、偏極・核・resolvent・具体的最小体、整数order・monodromy、曲線・twist・対応、Prym/Kummer、粗norm、全MW、非Kummer判定、14曲線上限と多重切断候補。 |
| `verify_d21.py` | 主原稿。有限二次形式とglue、Hilbert群、period・逆周期・絶対正規化、Euclid証明書、Torelli再構成の交点、quadric・九境界・cusp fan・weight格子。 |

**検証状態（2026-12-01 / v2.4）：** `verify_fermat.py` の通常の全実行と `--splitting-field` 指定の実行がともにexit 0で終了した。後者の14件には三切断からの係数回収を含む。通常実行では公開96次多項式、32本の二軌道、全短元・frameなど既存の証明書も全て通過した。`verify_d21.py` と `verify_d12.py` は2026-12-01 / v2.2時点の全実行で正常終了しており、以後コードは変更していない。今回は再実行していない。他四本は2026-11-30の既存確認状態を保持する。保存した検算はSymPyだけで再現でき、探索時のPARI/GPや文献のMaple環境を必須依存にしない。

AのPF同定・整数比較・全monodromy・全fiberのTorelliの依存順と見かけ特異点の除去、Bの整数飽和に依存しない48次最小体、Cの単数指標・H²障害・偏極付きfield of moduliを重点的に論理点検した。Cの偏極の系は三担当の独立論証で一致した。Bhargava–Ho–Kumar、Elkies–Kumar、MilneのRosati正値性、Fité–Guitartの訂正版、Lafaceの定義、Mazur–Rubin–Silverbergのtwist分類を一次本文で照合した。Silverberg 1992は書誌・要旨のみの確認で、証明入力には使わない。これは指定範囲のAI点検と厳密計算であり、三稿の全証明の包括的な再証明、人間による最終検証、形式証明、網羅的な新規性調査ではない。

## 管理と再開

研究方針→[AGENTS.md](AGENTS.md)→A/B/Cの該当公表稿→必要な研究ノート・コードの順に読む。研究全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。本repoはpublic。通常コミット・main保存後にhubの本研究項目を更新する。公開範囲を変えず、force push・Actionsの追加や起動は行わない。GitHub段階の定常的なLibrary二重保存・ZIPは不要。
