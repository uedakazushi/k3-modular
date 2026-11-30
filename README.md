# K3曲面族と保型形式

2026-11-30 / v1.11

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
| Fermat型 | 全MW・Galois・Coxeter–Todd・三frameと1404pencilを保持。中心pencilのperiod=index=2と次数16の最小定数体を区別。三つのNikulin中間商を全て決定し、第一商はMW格子D4(3/4)・T=U(3)²、残る二商はJacobianのMW格子D4(3/2)・整数T=Λ(3)（det Λ=16）。第三商はQ(t)上非自明なtorsorでQ(i)上に点を持つ。三involutionはK3自己同型共役で二型となる。次数4対応の半分による整数超越格子のGalois同変等長も保持 | 「有理な中心pencil」「二つのNikulin商と次数16の最小定数体」「三つの中間商：二つの格子型と実点を持たない商」 |
| 判別式12 | 六偏極・全十五核・八Richelot式・相対最小体定理・BFS八商を保持。判別曲線上では整数T=〈2,2,−6〉、End⁰の四元数判別式6、全整数環の被約判別式12。三つの2次商は最大orderの一商と被約判別式24の二商に分かれ、三つの異なる主偏極曲線を与える。五点の慣性はすべて位数2、良い極限Tは〈2,2〉と2A2。係数P¹はsignature (0;2,2,2,2,2)の判別核周期orbifoldと同型、全超越monodromyはÕ⁺(T)。全直交商はΔ(2,4,6)、次数6のS3商を明示。最大order商のBG座標j(t)、sextic、Mestre障害(3,t²+3)を決定し、genericなQ(t)模型の不存在と二次定数拡大上の存在を証明 | 「判別曲線の四元数乗法・整数周期群・種数2曲線」とその整数order・三商・慣性・三角群・周期一様化の各小節 |
| 判別式21 | 絶対period・整数cycle・周期開埋込み・Q有理quadric・九境界成分と主因子を保持。二軸上の逆周期を全次数で求め、PSL cuspの二つの(−5)曲線との因子付値・正規化を同定。因子交換後の解消鎖は(−2,−3,−3,−2)。非零・非負整数のcusp方向のN²と飽和weight格子を明示する | 「弱del Pezzo解消と九つの境界成分」「係数軸の閉じた逆周期とHilbert cuspの二成分」 |
| 例外型隣接 | Segre全環・blowup・半Hodge twist・唯一のΣ≃X(1)境界と中心fiber・補空間の整数MHSを保持。Segre係数g12=tによる射影平坦退化を構成し、一般fiberの無限遠特異点D14+A2+A1とK3最小解消を証明。滑らかな導手の有限部分では一回のblowupで半安定模型となり、tube周期の極限を導手周期へ同定。大域半安定化と整数LMHSは未構成 | 「導手の整数コホモロジーと二つの混合Hodge構造」「一つの実際のK3退化と導手近傍の半安定模型」 |

Fermat型の格子定理、Kummer判定、格子の一意性、自由な保型形式環、準引戻しの一般定理は指定した一次文献を入力とする。一般の指数16のglueはKumar–Kuwataの既知構成であり、ここではFermat係数の全基底と整数行列を明示する。K₁₂の全群同定にはConway–Sloaneの位数とNebe–Sloaneの明示行列を使う。D12のtorsorと整数Hodge格子の関係はMeinsma–Shinder、very generalなHodge自己準同型環の議論はCattani–Deligne–KaplanのHodge locus定理を入力とする。D12の二パラメータ族の一般アーベル面Aが主偏極を持たないという結果、判別曲線上で主偏極が生じる結果、二つの非Kummer曲面ỸとJの判定を区別する。

整数Hilbert群にはHauffe–Waschbüsch–Krieg、位数3の不変格子にはGarbagnati–Prieto、周期系の完全性には代数的period mapとmonodromyの既約性を用いる。D21の全monodromyの証明ではnorm-Euclid性を有限の有理数証明書で示し、有限体積性にはBorel–Harish-Chandraを使う。対角のlevel7級数と保型表示はCooper–Guillera–Straub–Zudilin、eta Hauptmodulとj式はMaierの既知結果であり、本族との正規化比較を証明する。例外型の係数周期同定にはClingher–Malmendier–Williams 2026のプレプリント、環と準引戻しにはWang–Williams等の定理を用いる。Segre側の生成重さ・Hilbert級数と有理型自由環はWang–Williams 2024の既知定理を使い、K3係数と正規化・導手の比較を加えた。自己Richelot現象はBruin–Flynn–Shnidmanの既知結果で、六偏極の配置の先行性は未確認。Richelot局所計数7+8・1+6+8はBrooks–Jetchev–Wesolowski、126頂点のグラフとframeはCrnković–Mikulić–Rodriguesの既知結果と比較し、本族の整数格子・切断への同定を直接証明する。root stackはCadmanの一般構成を使い、半Hodge twistを座標から求める。Richelot式の算術的twistはBruin–Doerksenを参照する。D21の大域再構成にはHuybrechtsの強Torelli、Borel代数性のBakker–Klingler–Tsimermanによる記述、Stacks ProjectのZariski主定理を用いる。全cuspにはGritsenko–Hulek–Sankaranの境界層別とEichler判定を用いる。弱del Pezzoの一般論はDolgachev、Du Bois判定と条件付き特殊化はSteenbrinkとKollár–Laza–Saccà–Voisinを参照する。D12の具体的BFS曲線の実乗法・単純性・toric reductionは同一次論文を入力とし、二次twistの一般構成にはMazur–Rubin–Silverbergを用いる。D21のcusp fanにはHirzebruchの理論を、例外型の重み付き超曲面のコホモロジーにはDolgachevの定理を使う。D12の判別曲線ではShioda–Inose・Kummer対応、奇unimodular格子、四元数orderの一般論、WahlとShepherd-Barronの同時解消を入力に、整数格子・order・慣性・周期次数を証明する。Hashimoto–Murabayashi、Baba–Granath、Bonfanti–van GeemenのQM族は整数orderと主偏極を指定して比較する。直接の証明・有限計算・外部入力の境界は本文と文献表に記した。

三つのD12商の選択は `P¹(F₂)`、D21の四glueは有限二次形式の等方直線 `P¹(F₃)` で説明される。D21では、補助格子の四つの上格子とHilbert群が動かす四つの下格子を区別する。後者の作用はA4、前者では選んだTを固定するC3作用。実際の二変数族の全monodromyにはdeterminant −1の反射も入り、十八個の代数類の固定・実構造・等covolumeの包含を用いて全判別核との等号を得る。整数標識の決定には、整数行列の存在だけでなく、生成する整数環・全不変格子の分類・偏極判別式を使う。指定したresidue形式を `(2πi)²` で割ると、Frobenius列ΠはT∨のperiod、G_FΠはTの整数cycle基底のperiodとなる。共通定数と𝕋のcycle代表は解決済みである。双対元のfull K3格子内の個別の埋込み代表は別課題として残す。

次の具体的な課題は、D12では最大order商との比較から元の主偏極面の種数2方程式・theta因子を復元し、決定済みのMestre conicから二次定数拡大上の具体式へ進むこと、D21では二軸のcusp比較を九境界成分全体の共通解消と具体的なHilbert形式へ広げること、Fermatでは1404pencilの自己同型軌道と全fiber型を分類すること、例外型では無限遠ADEの同時解消を中心まで延ばして大域半安定化と極限整数MHSを構成することである。

主張の範囲を区別する。D21の一般次数1、九境界成分と主因子、二軸の因子付値・正規化とHilbert cuspの比較は解決済みだが、境界近傍全体の同型や九成分を含む共通解消、具体的なHilbert形式による表示は未決定である。明示的なQ有理模型をcanonical modelと算術的に同定せず、異符号のElkies–Kumar K3模型との直接的な有理同定の障害も保持する。D12の相対最小定義体定理は全実自己準同型体・全自己準同型の基礎体上定義・幾何学的単純性を仮定し、非可換な四元数乗法曲線にはそのまま適用できない。この曲線の元の主偏極面(A,d)と最大order商(A*,θ*)を区別し、最大order商に対応するgenericな種数2曲線のQ(t)模型はMestre障害により存在せず、Q(i)(t)とQ(√3)(t)上では定義できる。元(A,d)の方程式とtheta因子の降下は未決定である。整数T、整数order、五点の正確な慣性、良い極限、周期一様化は解決済みである。周期orbifoldの同定を全K3 moduli stackの同型へ拡張せず、二次底変換後の滑らかなproper解析延長の射影性も主張しない。D12の実monodromy48/S4は普遍族とfull√3-level族の結果であり、元の二パラメータq族の結果ではない。Fermatの1404は異なるfiber類の数で、次数16は中心pencilを保つ同型の最小定数体である。第三中間商とそのJacobianのQ上の同型、Q(i)の唯一最小性、三involution以外を含めた自己同型分類は主張しない。全H²のGalois表現と整数超越格子の等長を混同しない。例外型の中心fiber・補空間のMHSと平滑化の極限MHSは別であり、Type II/IIIの既存帰結には滑らかなK3への射影平滑化を仮定する。構成した重み付き係数模型の一般fiberにはADE特異点があるため、この帰結を直接適用しない。無限遠の同時解消、係数によるBaily–Borel cusp位置、Kulikov模型、境界込みのmoduli stack比較は残る。全K3自己同型群、D12以外を含む特殊点表の全格子・stabilizer、点配置商の整数Picard群も未完。新規性の全体調査と人間による最終確認は未了である。

## 組版

必要環境はLuaLaTeX、LuaTeX-ja、latexmk、BibTeX、標準AMS/LaTeXパッケージ、日本語フォント（TeX LiveのHarano Ajiを推奨）。repo直下で実行する。

```sh
latexmk
```

出力は `build/k3-modular.pdf` と `build/k3-modular.synctex.gz`。`.latexmkrc` と `.vscode/` はresearch-hubの設定に基づき、LaTeX Workshopのlatexmkレシピと同じ出力先を使う。PDF・組版中間物はGitに含めない。

**組版確認状況：** LuaHBTeX 1.18.0・latexmk 4.86で239頁のPDFとSyncTeXを生成した。未解決参照・引用、文字欠落、Overfull/Underfullはない。RSFSの4.5ptから5ptへのフォント代替警告だけが残る。全239頁の一覧と、D12追加部分25頁・冒頭4頁・検証範囲と文献5頁の計34頁の個別表示を確認した。VS Code UI上での操作とSyncTeX往復は未実施。実行環境ではLuaTeX-ja等とType1 mapを補い、フォントキャッシュを出力先内に配置した。通常のTeX Live環境では上記コマンドを用いる。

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
| `verify_exceptional.py` | Z/Q隣接とHodge形式、判別式の定数・符号、I4/I5の例、E8/E7/D5/A4/A3への根の射影、正規化・導手・準引戻し、triality被覆、A4の偶数部分と安定化群、Segreの小行列式・導手・Hilbert級数、A3のresultant・判別式・κ²交差・法線係数、Segre全環と導手のglue・群・Hilbert恒等式、重さ2の有理型chart、I6/I3*の例、blowupの二chart・格子指数・discrepancy、二乗根Hodge座標、中心fiberの正規化と楕円導手、全cuspの有限判別形式・binary簡約・glue、射影正規化・反標準次数・log residue；導手制限(6,−2)、primitive根格子・双対・Smith形、pinch pointの商、節点導手とEuler数；射影K3係数族・例外パラメータ・無限遠D14+A2+A1・有限chartのblowup・conic bundle・反対留数・tube周期の局所形・節点導手の接触 |
| `verify_fermat.py` | F6とInose商、Hecke節点とCM−15、全十六本の数体上の交点、tetracode・二進glue・全Gram行列、次数48のGalois作用と固定格子、K₁₂の整数基底、幾何群144・混合群1,152、三次deckによる3-modularity、756最短切断の軌道、追加involutionと位数78,382,080の置換群、指数9のglueとNS非延長、全O(M)・判別核、1,848最小ベクトルと内在的補格子、126六角形・2835辺・567frame・指数64のcode・三frameの幾何算術作用、1404pencil類、quartic・Jacobian・12I2、11分解と32新切断、全新MW高さと算術的不変部分、二つの有理形と次数4写像；二段のNikulin商・Klein四元群、4I4+8I1、2-descentの行列とD4(3/4)、整数pullback、SD16のinvolutionと最小定数体の偶奇証明書；三中間商のquartic・Jacobian・fiber・全2-descent・D4(3/2)の飽和・NSの2-primary glue・35平面による整数T・二共役型 |
| `verify_d12.py` | 三つのアーベル商の整数H₁/H¹・実乗法・NS/T、別のNikulin被覆の全MW・35候補の選別・全直交群、補助quarticのTate変換とJacobian、period/indexの入力、JのNS/Tと指数2拡大の選別、Brauer類の全16剰余類と15指標、pull/push行列・次数の整数性条件、九個のHomイデアル、六偏極と九Richelot核、四Kummerの全次数条件、全十五核とorder、立方体と48元の群、判別式48からの全十五商、全matchingと八Richelot式、四次・八次resolvent、判別式twist、level群のmod 2像；具体的BFS曲線の三対・四次resolvent・radical表示・D4作用、八核の単純推移性、二実根と偏極平方の符号、CM反例の次数3写像；判別三次曲線の正規化・五除外点・fiber衝突・MW指数制約・NSの行列式と判別群・rank 3 Tの判別形式条件・主偏極候補のunimodular形式・四元数行列・有限monodromyの格子条件；整数三次格子のglueと判別群、全orderとHumbert/Rosati形式、三商のNS・order・偏極、五点の座標拡大・fiber・格子と慣性、三角群と判別核、S3商・全分岐・内部CM格子；Cliffordの左右作用・偏極付きBG基底・j(t)・Mestre四元数同型・sextic判別式 |
| `verify_d21.py` | 全2187元の有限二次形式と四glue、局所商・可除因子・Hilbert作用、SL₂(O/3)全648元とlevel、周期系・平坦接続・対数解・逆周期、A1/A2、対角の整数交換・対称平方・level7のq正規化とj対、Fricke反射と判別核、基本行列による生成、不変実形式の線形代数、256閉矩形のnorm被覆、整数環の行列単位生成、四不変格子と双対・判別核、整数消滅根と対角類、正実potential・Hessian、transport基底・絶対周期・先頭係数、三次商のresidue倍率、ample類の交点、係数作用のSmith形・deck kernel、全直交商の対称座標・分岐、行列式被覆とlevel7の制限；分岐四次曲線の全特異点、quadricの順逆変換・有理表示・Witt形・二involution、二形式・九境界成分・主因子・Galois作用；二軸の全次数逆周期・unit平方と二曲線fan・法線遷移・因子交換の固有値・解消鎖・N²・飽和weight格子 |

**計算・参照確認状況：** v1.11ではD12の新たな厳密検算98群（整数格子15、三商26、慣性18、三角群11、周期写像10、BG比較18）と26の記号行列恒等式、整数orderの六つのparity場合を検算した。変更した `scripts/verify_d12.py` を全実行し、正常終了した。他の六スクリプトは変更せず、2026-11-30のv1.10確認時に全実行して正常終了している。本文の898ラベルと文献表の63キーに重複・参照欠落はない。追加証明はAIによる独立点検を行い、本文・README・方針の主張と未解決箇所を整合させた。有限計算を、整数格子の一意性・同時解消・周期写像の代数性・四元数乗法・Galois降下の形式証明とは扱わない。新規性の全体調査、人間による最終確認、形式証明器での検証は未実施。

## 現行資料

| ファイル | 役割 |
|---|---|
| [00_research_plan.md](00_research_plan.md) | 現在の目標・達成基準・次の課題と一般保存原則 |
| [AGENTS.md](AGENTS.md) | 数学的主張、再現、保存、hub更新の実行指示 |
| [papers/k3-modular.tex](papers/k3-modular.tex) | 本文を持つ一つの統合研究ノート・主原稿 |
| [papers/references.bib](papers/references.bib) | 必要な文献と固定版への参照 |
| [scripts](scripts) / [requirements.txt](requirements.txt) | 厳密計算の再現資産 |

正本は本repoの `main`。リポジトリはpublic（2026-11-30確認）。GitHubでの公開と、論文の完成・投稿・受理を区別する。研究全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。
