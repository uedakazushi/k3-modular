# K3曲面族と保型形式

2026-11-30 / v1.15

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
| 判別式12 | 六偏極・全十五核・八Richelot式・相対最小体定理・BFS八商を保持。判別曲線上の整数T=〈2,2,−6〉、整数orderの被約判別式12・6・24、五点の位数2慣性、判別核への周期一様化と全超越monodromy、Δ(2,4,6)へのS3商を確定。元(A,d)のC_mとQ(i)五次式、最大order商の両定数二次体上の模型・CM24曲線を明示。very generalな両面間の全isogeny次数は2m²（mは正整数）で、主偏極の定数倍を引き戻すisogenyはない。二つの(1,2)偏極の逆三商は全て元へ戻り、最小双次数(2,2)対応をtwist・微分まで明示。canonical商の主偏極最小体は三つの六次体、逆商は三次体上の明示twist。Prymの楕円商はLegendre twistとなる。canonical Prym KummerをQ(m)上で明示し、次数2写像・有理切断・二形式・12I2を確定。元Y_tの全MW・最小切断体と粗Q(j)上の三次ノルム模型を明示。三つのfiberwise商と別の接線比被覆は全て非Kummer。全切断とfiber成分によるdisjoint配置は最大14本 | 「元曲面の全切断と三つの二次isogeny」「三つの商の整数超越格子」「接線の比を平方根化するNikulin被覆」「既知fiber成分と全切断からのdisjoint配置の上限」から再開 |
| 判別式21 | 絶対period・整数cycle・周期開埋込み・Q有理quadric・九境界成分と主因子を保持。二軸上の逆周期を全次数で求め、PSL cuspの二つの(−5)曲線との因子付値・正規化を同定。因子交換後の解消鎖は(−2,−3,−3,−2)。非零・非負整数のcusp方向のN²と飽和weight格子を明示する | 「弱del Pezzo解消と九つの境界成分」「係数軸の閉じた逆周期とHilbert cuspの二成分」 |
| 例外型隣接 | Segre全環・blowup・半Hodge twist・唯一のΣ≃X(1)境界と中心fiber・補空間の整数MHSを保持。Segre係数g12=tによる射影平坦退化を構成し、一般fiberの無限遠特異点D14+A2+A1とK3最小解消を証明。滑らかな導手の有限部分では一回のblowupで半安定模型となり、tube周期の極限を導手周期へ同定。大域半安定化と整数LMHSは未構成 | 「導手の整数コホモロジーと二つの混合Hodge構造」「一つの実際のK3退化と導手近傍の半安定模型」 |

判別式12の元の曲線は `C_m:y²=(u²−2u−2)(u⁴−4u³−8mu−4m)`、`m(t)=−((t−r)/(t+r))³`、`r²=−3` である。Q(i)(t)上では `y²=x(x⁴+8x³+κx²+16x−4)`、`κ=−4it(t²−9)/(t²−1)` と書ける。genericなMestre障害は定数Hamilton類 `(−3,−2)≅(−1,−1)` で、Q(t)にもR(t)にも模型はない。最大order商の障害 `(3,t²+3)` とは異なる。最大order商にはBG座標 `j(t)=−16(t²−1)²/(t²+3)³` からQ(√3)(t)上の七項式とQ(i)(t)上のsexticを構成し、どちらもt=0,±3で滑らかなCM24曲線へ延長した。各表示のtwistと順逆変換を本文で指定する。

C_m模型の三つの自己Richelot分割と微分行列を明示し、genericなJacobianの全自己準同型の最小定義体をQ(m)上では `Q(m)(a,ω)`、`a⁶=m`、`ω²+ω+1=0`（次数12、二面体群）、Q(r)(t)上では `a²=−(t−r)/(t+r)` による二次拡大と決めた。元曲線と最大order曲線の間には全次数2m²という障害があるため、Richelot isogenyの鎖では両者を結べない。次数2 isogenyを誘導する最小双次数(2,2)の曲線対応と、主偏極を2倍する(2,2)-isogenyを区別する。

元曲線の粗moduli函数体は **Q(j)** である。二つの絶対不変量のS=m+1/mに関する次数が2と3であることから証明した。粗jを保ったMestre障害は **(3j(27j+16),−2)**、模型を定義する唯一の最小代数的定数体は **Q(√−2)** であり、その上の二因子sexticとtwistを明示した。最大order商の障害との差は **(−1,−(27j+16))**。元曲線の追加自己同型が現れる滑らかな粗点は正確に **j=−16/27,1296/125** である。Q(i)(t)模型とQ(i)(j)模型の不存在を区別する。

Bending多項式をB_N、N=a³、m=a⁶とすると、**D_N^-:Y²=B_N/N と C_m** の間の双次数(2,2)対応を、一つの双二次式P_a(x,u)=0とその導函数で明示した。誘導する次数2 isogenyの微分行列は **M=[[0,a⁻²],[a⁻¹,−a⁻¹]]**、転置は **D=[[0,a],[2a²,−a]]** で、合成は2+√2作用となる。指定された対応の最小体はQ(N)(a)、入力を無twistのB_Nに固定してC_mへ写す対応ではQ(N)(√a)である。転置核はG0=u²−2u−2のWeierstrass対H*なので、自然な商 **P_m=Jac(C_m)/H*** はQ(m)(a)上でJac(D_N^-)と同型になる。

この指定された算術商の整数NSは **〈4〉⊕A2(−1)**、基底e0,e1,e2の引戻しは2d,dη,dζである。二面体Galois作用から、任意の有限拡大F/Q(m)上でP_mが主偏極を持つことは、**Q(m)(a), Q(m)(ωa), Q(m)(ω²a)** の少なくとも一つをFが含むことと同値である。最小次数は正確に6。これは偏極準同型の定義体であり、個々のtheta線束の降下とは区別する。一方、e0の三つの主偏極商は各三次体Q(m)(b)、b³=m上で **P_m→Jac(v²=bF_m(u))** と書ける。Q(√−3)(t)上では三kernelが全て定義されるがP_mに主偏極はなく、a²=−(t−r)/(t+r)の二次拡大が必要である。BendingのQ(N)模型とcanonicalなP_mを無条件に同じ算術形と見なさない。

P_m自身は基礎体Q(m)上で、**D_m:{w²=G0(x), v²=G4(x)}→E_m:{v²=G4(x)}** のPrymと同型である。D_mは種数3、E_mは種数1で、制限偏極ℓ=e0は(1,2)型、**K(ℓ)=q*E_m[2]**。楕円商は **Y_E²=X³+3mX+m(m−1)**、j(E_m)=−1024/j と書ける。t基底では **λ=(t+1)/2, δ=−6(t−r)/(t+r)²** としたLegendre twist **Z²=δT(T−1)(T−λ)** に正確に同型である。種数3の八次式・二つの被覆・微分と、次数8のJac(C_m)×E_m→Jac(D_m)も明示した。この楕円族とcompact四元数周期族のHodge構造やorbifoldは同一視しない。

canonicalなPrymのKummer **Km(P_m)** を、主偏極や定数拡大を加えず **Q(m)** 上で `η²=(3ξ²+16)(𝔉ξ+𝔊)` と明示した。係数𝔉,𝔊は底hの四次式である。Km(Jac(C_m))も同じ底の四次式で与え、`ξ=8z/(1−3z²), η=4(1+3z²)Z/(1−3z²)²` により次数2商を構成し、Abel微分からの二形式を正確に追跡した。sourceにもQ(m)(h)上の明示切断がある。幾何的にsourceは4I4+8I1・MW階数5・高さ行列式3、targetは12I2・階数5・行列式3/8で、自由MW群の像の指数は16、双対では2である。種数3の対称積から得る逆向きの次数2被覆は **Km(P_m^∨)→Km(Jac(C_m))** であり、P_m自身と双対を区別してresultant模型を与えた。

元のK3の明示2-isogeny商 **Y_t** の **I0*+2I4+5I2** 型pencilについて、全MW自由基底P,Qの高さ行列を **diag(1,3/2)**、全切断の最小係数体を **Q(t)(√(3(1−t)),√6)**（次数4）と決めた。三つのfiberwise二次商の全基底も明示し、最小切断体の次数は順に **8,4,8**。整数超越格子は第一・第三商で **〈4,4,−6〉**、第二商で **〈8,2,−6〉** となり、very generalな三商は全て非Kummerである。従ってcanonicalなPrym Kummerをこの三つから選ぶ方針は採らない。

**t↦−t, t↦(3−t)/(1+t)** の正確なS3作用から得た粗体降下を、**c=−4/j**, **E_c=Q(c)[e]/(e³−ce−c)** として **Z²=−6(2X1+3X2)Norm_Ec(X0+eX1+e²X2)Q_c** と明示した。ここで **Q_c=−3X0²+4cX1²+12cX1X2−4cX0X2**。二形式も **ΩY/j′(t)=−c²dX0∧dX1/(2Z)** と正規化した。これは函数体上の滑らかな射影K3の降下であり、粗j直線全体上の滑らかな族の構成とは区別する。

二接線の比の平方根から別のNikulin被覆 **𝒵_a→Y_t** も構成した。そのfiberは **2I4+8I2**、全MW格子は **〈1/2〉⊕A2(1/2)**、整数Tは **〈8,2,−6〉** であり、この被覆も非Kummerである。全切断の最小係数体は **Q(a)(√(a+1),√6,√(a²+a+1))**（次数8）。同じ抽象Tを持つ第二商との曲面同型は主張しない。

very generalな元Y_tでは、このpencilの**全切断と全特異fiber成分から選べる互いに素な(−2)曲線は最大14本**である。切断の平行移動と高さ≤4への有限化、38候補を13群へ分ける明示交点証明書、上限を達成する14本を与えた。従って16本のKummer配置には少なくとも二本の次数2以上の多重切断が必要であり、次はその構成または別のpencilを用いる。CM特殊化で増える切断には、この上限をそのまま適用しない。

接線比被覆は幾何的には既存の非Kummer被覆族の、S3で移した判別曲線上の特殊化である。係数体上では **D0=−6a⁴/(a+1)** の定数twistと底変換を明記して比較した。さらに元Yの初期pencilをS3で移した **2I1*+I4+3I2** 型表示を回収し、全MW生成元の高さ **3/2**、最小切断体 **Q(a,√6)** を決めた。その唯一の二次商は **a′=−1/(a+1)**、**t′=(t+3)/(1−t)** の元X族へ正確に戻る。独立な新しいpencil軌道・被覆族とは数えず、既存対応の具体化と特殊化の算術構造として扱う。

16曲線配置を目指す次の入力として、明示14本の原始閉包指数8、14本に直交する次数4の四つの有効(−2)類、互いに直交する次数8・10の有効(−2)類をNS座標で保持した。有効性・整数性・交点は確認したが、既約性・曲線方程式・実際の16本配置は未証明である。まず次数8・10の類の線形系と固定成分を調べる。

Jac(C_m)のKummerも六接線模型からQ(j)上へ明示降下し、その接触conicのBrauer類は元曲線のMestre類を保持する。中心[-1]による**アーベル面の二次twistはKummer商で消える**ため、Kummer対応だけから曲線の二次twistを一意に選ぶ目標は採らない。元Y_tの平面deckの固定有理曲線は5本、標準六接線deckでは6本なので、そのdeckを保持するCremona比較は不可能である。六接線の有理交点pencilは幾何的に2I0*+6I2だが、Q(m)(ℓ)、指定t代入後のC(t)(ℓ)上ではperiod=index=2であり、Jacobianへの置換は元の函数体を保たない。これらは曲面自体の同型を否定する障害ではない。

Fermat型の格子定理、Kummer判定、格子の一意性、自由な保型形式環、準引戻しの一般定理は指定した一次文献を入力とする。一般の指数16のglueはKumar–Kuwataの既知構成であり、ここではFermat係数の全基底と整数行列を明示する。K₁₂の全群同定にはConway–Sloaneの位数とNebe–Sloaneの明示行列を使う。D12のtorsorと整数Hodge格子の関係はMeinsma–Shinder、very generalなHodge自己準同型環の議論はCattani–Deligne–KaplanのHodge locus定理を入力とする。D12の二パラメータ族の一般アーベル面Aが主偏極を持たないという結果、判別曲線上で主偏極が生じる結果、二つの非Kummer曲面ỸとJの判定を区別する。

整数Hilbert群にはHauffe–Waschbüsch–Krieg、位数3の不変格子にはGarbagnati–Prieto、周期系の完全性には代数的period mapとmonodromyの既約性を用いる。D21の全monodromyの証明ではnorm-Euclid性を有限の有理数証明書で示し、有限体積性にはBorel–Harish-Chandraを使う。対角のlevel7級数と保型表示はCooper–Guillera–Straub–Zudilin、eta Hauptmodulとj式はMaierの既知結果であり、本族との正規化比較を証明する。例外型の係数周期同定にはClingher–Malmendier–Williams 2026のプレプリント、環と準引戻しにはWang–Williams等の定理を用いる。Segre側の生成重さ・Hilbert級数と有理型自由環はWang–Williams 2024の既知定理を使い、K3係数と正規化・導手の比較を加えた。自己Richelot現象はBruin–Flynn–Shnidmanの既知結果で、六偏極の配置の先行性は未確認。Richelot局所計数7+8・1+6+8はBrooks–Jetchev–Wesolowski、126頂点のグラフとframeはCrnković–Mikulić–Rodriguesの既知結果と比較し、本族の整数格子・切断への同定を直接証明する。root stackはCadmanの一般構成を使い、半Hodge twistを座標から求める。Richelot式の算術的twistはBruin–Doerksenを参照する。D21の大域再構成にはHuybrechtsの強Torelli、Borel代数性のBakker–Klingler–Tsimermanによる記述、Stacks ProjectのZariski主定理を用いる。全cuspにはGritsenko–Hulek–Sankaranの境界層別とEichler判定を用いる。弱del Pezzoの一般論はDolgachev、Du Bois判定と条件付き特殊化はSteenbrinkとKollár–Laza–Saccà–Voisinを参照する。D12の具体的BFS曲線の実乗法・単純性・toric reductionは同一次論文を入力とし、二次twistの一般構成にはMazur–Rubin–Silverbergを用いる。D21のcusp fanにはHirzebruchの理論を、例外型の重み付き超曲面のコホモロジーにはDolgachevの定理を使う。D12の判別曲線ではShioda–Inose・Kummer対応、奇unimodular格子、四元数orderの一般論、WahlとShepherd-Barronの同時解消を入力に、整数格子・order・慣性・周期次数を証明する。Hashimoto–Murabayashi、Baba–Granath、Bonfanti–van GeemenのQM族は整数orderと主偏極を指定して比較する。Bendingの最大order族と次数2 isogenyの公式を入力に、元の主偏極面の曲線、三つの自己Richelot対応、全自己準同型の定義体を同定する。Kummerの六接線構成とtwistの区別はvan Geemen–Top、(1,2) Kummerのpencilと二次被覆はClingher–Malmendier、quarticのJacobian公式はFisherの一次資料と比較する。本族のQ(m)降下・係数S3作用・粗ノルム模型・全MWと最小切断体・格子判定・配置上限の新規性は未確認。直接の証明・有限計算・外部入力の境界は本文と文献表に記した。

三つのD12商の選択は `P¹(F₂)`、D21の四glueは有限二次形式の等方直線 `P¹(F₃)` で説明される。D21では、補助格子の四つの上格子とHilbert群が動かす四つの下格子を区別する。後者の作用はA4、前者では選んだTを固定するC3作用。実際の二変数族の全monodromyにはdeterminant −1の反射も入り、十八個の代数類の固定・実構造・等covolumeの包含を用いて全判別核との等号を得る。整数標識の決定には、整数行列の存在だけでなく、生成する整数環・全不変格子の分類・偏極判別式を使う。指定したresidue形式を `(2πi)²` で割ると、Frobenius列ΠはT∨のperiod、G_FΠはTの整数cycle基底のperiodとなる。共通定数と𝕋のcycle代表は解決済みである。双対元のfull K3格子内の個別の埋込み代表は別課題として残す。

次の具体的な課題は、D12では少なくとも二本の多重切断を含む16曲線配置、または別の楕円構造から、元Y_tの粗ノルム模型をJac(C_m)のKummerと直接同定してPrym Kummerへの次数2写像を得ること、D21では二軸のcusp比較を九境界成分全体の共通解消と具体的なHilbert形式へ広げること、Fermatでは1404pencilの自己同型軌道と全fiber型を分類すること、例外型では無限遠ADEの同時解消を中心まで延ばして大域半安定化と極限整数MHSを構成することである。

主張の範囲を区別する。D21の一般次数1、九境界成分と主因子、二軸の因子付値・正規化とHilbert cuspの比較は解決済みだが、境界近傍全体の同型や九成分を含む共通解消、具体的なHilbert形式による表示は未決定である。明示的なQ有理模型をcanonical modelと算術的に同定せず、異符号のElkies–Kumar K3模型との直接的な有理同定の障害も保持する。D12の相対最小定義体定理は全実自己準同型体・全自己準同型の基礎体上定義・幾何学的単純性を仮定し、非可換な四元数乗法曲線にはそのまま適用できない。この曲線の元の主偏極面(A,d)と最大order商(A*,θ*)を区別する。両者のgenericなQ(t)模型はそれぞれ異なるMestre障害により存在せず、元曲線にはさらにR(t)模型もない。元曲線のQ(√−3)(t)・Q(i)(t)模型、最大order曲線のQ(i)(t)・Q(√3)(t)模型と滑らかなCM特殊化は明示済みである。全次数2m²と主偏極相似の不存在、逆三商・最小双次数対応の主張はvery generalな点での幾何学的結果であり、CM点へそのまま特殊化しない。Bending模型と元曲線の指定twistを結ぶ最小双次数対応と、その転置・核・微分・最小体は明示済み。元Y_tとJacobianのKummer模型の係数体上の直接同定は未完成である。PrymのKummerと次数2写像、元Y_tの別pencilと係数S3作用は構成済み。曲線の中央二次twistはKummer商で消えるため、その一意復元は目標にしない。整数T、整数order、五点の正確な慣性、良い極限、周期一様化は解決済みである。周期orbifoldの同定を全K3 moduli stackの同型へ拡張せず、二次底変換後の滑らかなproper解析延長の射影性も主張しない。D12の実monodromy48/S4は普遍族とfull√3-level族の結果であり、元の二パラメータq族の結果ではない。Fermatの1404は異なるfiber類の数で、次数16は中心pencilを保つ同型の最小定数体である。第三中間商とそのJacobianのQ上の同型、Q(i)の唯一最小性、三involution以外を含めた自己同型分類は主張しない。全H²のGalois表現と整数超越格子の等長を混同しない。例外型の中心fiber・補空間のMHSと平滑化の極限MHSは別であり、Type II/IIIの既存帰結には滑らかなK3への射影平滑化を仮定する。構成した重み付き係数模型の一般fiberにはADE特異点があるため、この帰結を直接適用しない。無限遠の同時解消、係数によるBaily–Borel cusp位置、Kulikov模型、境界込みのmoduli stack比較は残る。全K3自己同型群、D12以外を含む特殊点表の全格子・stabilizer、点配置商の整数Picard群も未完。新規性の全体調査と人間による最終確認は未了である。

## 組版

必要環境はLuaLaTeX、LuaTeX-ja、latexmk、BibTeX、標準AMS/LaTeXパッケージ、日本語フォント（TeX LiveのHarano Ajiを推奨）。repo直下で実行する。

```sh
latexmk
```

出力は `build/k3-modular.pdf` と `build/k3-modular.synctex.gz`。`.latexmkrc` と `.vscode/` はresearch-hubの設定に基づき、LaTeX Workshopのlatexmkレシピと同じ出力先を使う。PDF・組版中間物はGitに含めない。

**組版確認状況：** v1.15はLuaHBTeX 1.18.0・latexmk 4.86で303頁のPDFを生成し、組版は正常終了した。未解決参照・引用、文字欠落、Overfull/Underfullはない。RSFSの4.5ptを5ptへ代替するフォント警告のみ残る。全303頁の縮小一覧と、追加節・概要・結論を含む32頁の個別画像を目視確認し、文字・数式・表の欠落やはみ出しは認めなかった。PDFとSyncTeXは同じbuild/に出力される。VS Code UI上での操作とSyncTeX往復は未実施。実行環境ではLuaTeX-ja等とType1 mapを補い、フォントキャッシュを出力先内に配置した。通常のTeX Live環境では上記コマンドを用いる。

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
| `verify_d12.py` | 三つのアーベル商の整数H₁/H¹・実乗法・NS/T、別のNikulin被覆の全MW・35候補の選別・全直交群、補助quarticのTate変換とJacobian、period/indexの入力、JのNS/Tと指数2拡大の選別、Brauer類の全16剰余類と15指標、pull/push行列・次数の整数性条件、九個のHomイデアル、六偏極と九Richelot核、四Kummerの全次数条件、全十五核とorder、立方体と48元の群、判別式48からの全十五商、全matchingと八Richelot式、四次・八次resolvent、判別式twist、level群のmod 2像；具体的BFS曲線の三対・四次resolvent・radical表示・D4作用、八核の単純推移性、二実根と偏極平方の符号、CM反例の次数3写像；判別三次曲線の正規化・五除外点・fiber衝突・MW指数制約・NSの行列式と判別群・rank 3 Tの判別形式条件・主偏極候補のunimodular形式・四元数行列・有限monodromyの格子条件；整数三次格子のglueと判別群、全orderとHumbert/Rosati形式、三商のNS・order・偏極、五点の座標拡大・fiber・格子と慣性、三角群と判別核、S3商・全分岐・内部CM格子；Cliffordの左右作用・偏極付きBG基底・j(t)・Mestre四元数同型・sextic判別式；全Homと導手・主偏極相似障害・二つの(1,2)偏極と逆三商；Bendingの係数変換・不変量比較・元曲線の三自己Richelotと微分行列・定義体；元曲線の定数Hamilton障害とQ(i)五次式、最大order商の両定数体模型・twist・順逆変換・CM特殊化；双二次対応・転置・微分・核・最小体、粗moduli・二障害とresidue・最小定数体・extra-aut二点、canonical商の全二面体部分群と整数NS/End・主偏極最小体・逆商twist、種数3Prym・楕円商・Legendre twist；六接線と粗j降下・period2の付値、canonical Prym KummerのQ(m)降下・商写像・有理切断・2形式、双対Prymのresultant・12I2、元Yの別pencil・45群の座標とS3関係・粗体降下；粗体ノルム模型34検査、全MW・三商57検査、整数NS/T30群、接線比被覆50検査、14曲線上限20群、S3帰還33検査、多重切断候補12群 |
| `verify_d21.py` | 全2187元の有限二次形式と四glue、局所商・可除因子・Hilbert作用、SL₂(O/3)全648元とlevel、周期系・平坦接続・対数解・逆周期、A1/A2、対角の整数交換・対称平方・level7のq正規化とj対、Fricke反射と判別核、基本行列による生成、不変実形式の線形代数、256閉矩形のnorm被覆、整数環の行列単位生成、四不変格子と双対・判別核、整数消滅根と対角類、正実potential・Hessian、transport基底・絶対周期・先頭係数、三次商のresidue倍率、ample類の交点、係数作用のSmith形・deck kernel、全直交商の対称座標・分岐、行列式被覆とlevel7の制限；分岐四次曲線の全特異点、quadricの順逆変換・有理表示・Witt形・二involution、二形式・九境界成分・主因子・Galois作用；二軸の全次数逆周期・unit平方と二曲線fan・法線遷移・因子交換の固有値・解消鎖・N²・飽和weight格子 |

**計算・参照確認状況：** v1.15では `scripts/verify_d12.py` を既存検算とともに全実行して正常終了した。追加分は粗体ノルム模型34検査、全MW・三商57検査、三商の整数NS/T30群、接線比被覆50検査、14曲線上限20群、S3帰還33検査、多重切断候補12群である。検査の群数・scalar数・複数係数をまとめた検査数を区別する。他の六スクリプトは変更せず、2026-11-30のv1.10時の全実行・正常終了を保持する。本文の1170ラベルと文献表の70キーに重複・参照欠落はない。追加証明は複数のAIで独立点検し、MorrisonのKummer判定、Clingher–Malmendier、Schütt–Shiodaの該当一次資料を確認した。有限計算を、全切断の飽和・Galois降下・格子分類・全曲線への有限化の形式証明とは扱わない。新規性の全体調査、人間による最終確認、形式証明器での検証は未実施。

## 現行資料

| ファイル | 役割 |
|---|---|
| [00_research_plan.md](00_research_plan.md) | 現在の目標・達成基準・次の課題と一般保存原則 |
| [AGENTS.md](AGENTS.md) | 数学的主張、再現、保存、hub更新の実行指示 |
| [papers/k3-modular.tex](papers/k3-modular.tex) | 本文を持つ一つの統合研究ノート・主原稿 |
| [papers/references.bib](papers/references.bib) | 必要な文献と固定版への参照 |
| [scripts](scripts) / [requirements.txt](requirements.txt) | 厳密計算の再現資産 |

正本は本repoの `main`。リポジトリはpublic（2026-11-30確認）。GitHubでの公開と、論文の完成・投稿・受理を区別する。研究全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。
