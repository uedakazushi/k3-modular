# K3曲面族と保型形式

2026-12-01 / v2.2

**最初に [研究方針](00_research_plan.md) を読む。** 正本は本repoの `main`。現在の成果を、公表用の独立した日本語LuaLaTeX五稿と一つの現行研究ノートに整理している。主原稿は **[papers/k3-modular.tex](papers/k3-modular.tex)**。公表用原稿の執筆と、著者による最終確認・投稿・受理を区別する。

**当面の最優先目標は、A＝判別式21、B＝Fermat型、C＝Richelot降下の三稿の完成。** 主定理の証明、一次文献との比較、厳密計算の再現、本文の整合と組版を優先する。D12の直接Kummer対応、D21九境界の全域比較、1404fiber類の軌道分類、大域LMHSは後続課題として保持し、三稿公表の前提にはしない。このA/B/Cは `e14` の三稿とは別の呼称である。

## 公表用原稿と現行研究ノート

| 原稿 | 主題と中心結果 |
|---|---|
| [k3-modular.tex](papers/k3-modular.tex) | **判別式21のK3族の整数周期とHilbertモジュラー境界**。全整数monodromy、絶対周期、周期開埋込み、明示quadric、九成分境界とHilbert cusp。主原稿。 |
| [fermat-torsors.tex](papers/fermat-torsors.tex) | **Fermat型K3曲面の楕円構造と算術的torsor**。全MW・Galois作用、1404fiber類、三つのNikulin商、period=index=2と次数16の最小定数体、公開96次多項式の体と48次体への降下。 |
| [richelot-descent.tex](papers/richelot-descent.tex) | **実乗法アーベル面のRichelot商と相対最小定義体**。六偏極・十五核・八次resolvent、一般的な相対最小体定理、自己準同型体の1の根による巡回上界、具体的八商と実模型の障害。 |
| [quaternionic-k3.tex](papers/quaternionic-k3.tex) | **判別式12のK3族に現れる四元数乗法と明示Kummer対応**。整数order・周期一様化、種数2曲線、算術的対応・Prym・Kummer模型、全MW・非Kummer商・十四曲線上限。 |
| [exceptional-degenerations.tex](papers/exceptional-degenerations.tex) | **例外型K3曲面の隣接と非正規境界**。正規化・導手、Segre全環、重み付きblowup、中心fiberの整数MHS・Chow群・低次ホモトピー、導手近傍の半安定退化。 |
| [research-notes.tex](papers/research-notes.tex) | **現行研究ノート**。公表稿に含めない比較模型、候補、四Kummer間の写像次数、外部入力、元資料の貢献表示。証明本文は公表稿と重複させない。 |

各公表稿は独立した概要・Introduction・主定理・証明・先行研究比較・未解決課題を持つ。元の統合資料の数学的内容は五稿または研究ノートに保持し、旧稿や過去の会話を再開の前提としない。共通設定は [preamble.tex](papers/common/preamble.tex)、共通文献は [references.bib](papers/references.bib)。著者欄は空欄であり、提供資料の著者情報は研究ノート末尾に保持する。各稿でAI利用と確認状態を開示する。

## 公表前に重点確認する事項

- **A/B/Cの証明補強。** Aでは平方free判別式とmonodromy整数環による整数比較を一般補題にし、PF系の同定に使う有限指数性と後の大域単射性の依存を分けた。Bでは全幾何的切断が16次体L上にあり各一本の係数体もLとなること、旧高さ4の32本が16本ずつの二軌道になることを証明した。Cでは以下の通り、核拡大の正確な巡回群を商の整数自己準同型環から決定した。
- **Fermatの全切断体。** 本稿の `K_MW=Q(∛2,(3+2√3)^(1/4),i)` は次数48。Salami–Shamsi Zargarの掲載版（JTNB 38 (2026), Theorem 1.5）は同じQ(t)上の楕円曲線に96を記載する。Salamiの公開コードの固定commit `d5a55c42a94b8dd37b4921e00948c0a7c05696c4` を直接照合し、最終96次多項式の剰余体を `K_MW(√2)` と同定した。再検証用の有理式証明書は `verify_fermat.py` に収録する。平行移動の逆変換と全切断の半線形降下から、元のQ模型では√2が不要となることを証明する。公開多項式の同定と、掲載Theorem 1.5との最小次数の不一致は区別する。全16基底とこの比較は著者による重点確認対象である。
- **Cの一般降下。** 自己準同型体を任意の数体Fとし、商の整数orderをO_A、Hom⁰の有限指標をχとすると、核体へのGalois群は `imχ/(imχ∩μ(O_A))` であり、次数は `|μ(F)|/|μ(O_A)|` を割る。全unit根が商のorderに残る場合はCMでも核の体が相対最小体になる。CM例の三次拡大をμ₆/{±1}として直接計算した。非可換な四元数乗法へは適用しない。
- **既知結果と貢献。** D21の同符号Hilbert曲面の複素有理性はHirzebruch–Zagierの既知結果で、原本のChapter I, Theorem 2への引用に訂正した。Fermatの格子と一般glue、自己Richelot、保型環の一般定理なども指定一次文献を入力とする。Butler–Elsenhans (2026) の切断体算法と、Shimura (1972) のfield of moduliへの非降下を導入で比較した。独自に証明した明示式・整数構造・降下結果と分け、新規性の網羅的確認は未了と明記する。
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

**組版状態（2026-12-01 / v2.2）：** LuaHBTeX 1.18.0・latexmk 4.86で全六稿が正常終了した。D21は58頁、Fermatは56頁、Richelotは27頁、四元数は117頁、例外型は45頁、研究ノートは29頁。最終ログに未解決参照・引用、Overfull/Underfull、欠字はない。Aの4・21–22・35–36頁、Bの43–44頁、Cの5–7頁、ノートの1頁を画像として目視し、追加した命題・証明・数式・参照の配置を確認した。RSFSの4.5ptを5ptへ代替する警告だけが残る。VS Code UI操作・SyncTeX往復は未実施。標準TeX Live以外の実行環境ではLuaTeX-ja・日本語フォントとType1 mapを補う必要がある。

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

| コード | 対応する原稿・検証対象 |
|---|---|
| `verify_ade.py` | 研究ノート。全係数・正規化・同時Laurent族・Jacobi基底。 |
| `verify_shiga.py` | 研究ノート・例外型稿。隣接座標変換、resultant、点配置と粗商。 |
| `verify_toric.py` | 研究ノート・四元数稿。楕円変換、period恒等式、交差行列、Siegel模型。 |
| `verify_exceptional.py` | 例外型稿。正規化・導手、根の射影、Segre環とHilbert級数、blowup、cusp、整数MHSの格子計算、局所半安定化。 |
| `verify_fermat.py` | Fermat稿。全基底・交点・glue、Galois作用、Coxeter–Toddと有限配置、1404fiber類、三中間商の全MW・整数T、最小定数体の偶奇証明書、公開96次多項式の体を同定する厳密証明書。 |
| `verify_d12.py` | Richelot稿・四元数稿・研究ノートの四Kummer節。整数H₁・NS・T、偏極・核・resolvent・具体的最小体、整数order・monodromy、曲線・twist・対応、Prym/Kummer、粗norm、全MW、非Kummer判定、14曲線上限と多重切断候補。 |
| `verify_d21.py` | 主原稿。有限二次形式とglue、Hilbert群、period・逆周期・絶対正規化、Euclid証明書、Torelli再構成の交点、quadric・九境界・cusp fan・weight格子。 |

**検証状態（2026-12-01 / v2.2）：** `verify_d21.py`、`verify_fermat.py`、`verify_d12.py` の全実行が正常終了した。Bの32本の二軌道と全短元列挙との一致、CのCM有限指標・スケーリング・核安定化群を追加し、追記後の全実行でも正常終了を確認した。既存の公開96次多項式の証明書も再確認されている。保存した検算はSymPyだけで再現でき、探索時のPARI/GPや文献のMaple環境を必須依存にしない。他四本は2026-11-30の既存確認状態を保持し、今回は再実行していない。

AのPF系・整数比較・全monodromy・大域周期写像、Bの全基底・最小切断体と中心pencil、Cの一般降下・精密上界・Richelot例を重点的に論理点検した。Hirzebruch–Zagierの原本、Salami–Shamsi Zargarの掲載PDF、Butler–Elsenhansの掲載本文、Shimuraの原本などを確認し、本文と引用を更新した。これは指定範囲のAI点検と厳密計算であり、三稿の全証明の包括的な再証明、人間による最終検証、形式証明、網羅的な新規性調査ではない。

## 管理と再開

研究方針→[AGENTS.md](AGENTS.md)→A/B/Cの該当公表稿→必要な研究ノート・コードの順に読む。研究全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。本repoはpublic。通常コミット・main保存後にhubの本研究項目を更新する。公開範囲を変えず、force push・Actionsの追加や起動は行わない。GitHub段階の定常的なLibrary二重保存・ZIPは不要。
