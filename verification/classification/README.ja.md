# $\mathrm{SL}_2(29)$ が作用する 112 次元の極値偶ユニモジュラー格子

[English](README.md)

自己同型群が $\mathrm{SL}_2(29)$ を含む112次元の正定値極値偶ユニモジュラー格子は、等長を除いて **15類** である。代表は L112.01–L112.15。L112.15 の最小二乗ノルムは [定理6.7](proof/ch6-minimum.typ) の計算機援用証明により10である。[検証手順](certificates/L112.15/REPLAY.md) から、整数証人、行列証明書、全範囲の探索記録をたどれる。

**本リポジトリは速報版（preliminary release）であり、内容は草稿で、査読を受けていない。** 証明は全 8 章のうち第 1–7 章と列挙についての付録を収めており（第 3–5 章と付録は 2026-10-25 に追加、未査読）、第 8 章は準備中である。L112.02–L112.14 の検証用データは 2026-10-25 に [certificates/](certificates/) に追加したが、未査読である。何が証明済みで、何が計算機援用で、何が計算で確認したのみで、何が未決かは、証明のステップごとに [STATUS.md](STATUS.md)（英語）にまとめてある。

この分類は $\mathrm{SL}_2(29)$ という対称性を仮定したうえでのものであり、112 次元の極値偶ユニモジュラー格子の全分類ではない。

## 結果

格子はすべて正定値とし、ベクトル $x$ のノルム（長さの二乗）を $(x, x)$ と書く。$n$ 次元の偶ユニモジュラー格子の最小ノルムは $2\lfloor n/24 \rfloor + 2$ 以下である（Siegel 1969、Mallows–Odlyzko–Sloane 1975。Conway–Sloane の *SPLAG* 第 7 章の系 21 を参照）。この上界を達成する格子を*極値*格子という。$n = 112$ では上界は 10 である。以下 $S \cong \mathrm{SL}_2(29)$ とする。

> **定理 A.** 下の表の 14 個の格子 $L_{112}^{(1)}, \dots, L_{112}^{(14)}$ は 112 次元の極値偶ユニモジュラー格子であり、互いに同型でない。それぞれの自己同型群は $\mathrm{SL}_2(29)$ と同型な部分群 $S$ をもち、$S$ は $\mathrm{Aut}(L)$ の正規部分群である。$\mathrm{Aut}(L)$ の位数は 1,169,280（1 個）、292,320（1 個）、48,720（10 個）、24,360（2 個）である。
>
> **定理 B.** $L$ を 112 次元の極値偶ユニモジュラー格子とし、その自己同型群が $\mathrm{SL}_2(29)$ または $\mathrm{PSL}_2(29)$ と同型な部分群を含むとする。このとき $L$ は $L_{112}^{(1)}, \dots, L_{112}^{(14)}$ のいずれか、または第 6 章の格子 $L_{112}^{(15)}$（最小二乗ノルム10、定理6.7）と等長である。
>
> **系.** 自己同型群が $\mathrm{SL}_2(29)$ または $\mathrm{PSL}_2(29)$ と同型な部分群を含む 112 次元の極値偶ユニモジュラー格子は、等長を除いてちょうど15類である。

ここで「同型」は、作用を忘れた整数格子としての同型（内積を保つ全単射）を指す。系が数えるのは格子の同型類であり、$S$ の作用まで込めた同型類（こちらのほうが細かい。[classification/](classification/) を参照）ではない。どの主張も、$\mathrm{SL}_2(29)$ または $\mathrm{PSL}_2(29)$ と同型な部分群が存在することだけを使い、自明な作用は考えない。$\mathrm{PSL}_2(29)$ の場合は別の主張として扱う：112 次元の極値格子で自己同型群が $\mathrm{PSL}_2(29)$ を含むものは存在しない（第 2 章 定理 2.12）ので、この場合に新しい格子は加わらない。

**定理の現状.** 各ステップが何に依拠するかは [STATUS.md](STATUS.md) に記してある。要点は次のとおりである。

- $L_{112}^{(1)}$ の極値性は、リポジトリ [roiban1344/112-dimensional-extremal-even-unimodular-lattice](https://github.com/roiban1344/112-dimensional-extremal-even-unimodular-lattice) で公開した計算機援用の証明による（未査読）。
- L112.03–L112.14 には、第5章の還元に必要な五つの列挙事実について完了済みの実行記録を用いた。還元と誤差境界を独立に検算し、Lean の定理型と公理一覧も再生成した。五つの列挙事実は Lean 定理の仮定である。
- L112.02 は、公開 Gram に対する二つの階数56の短殻、軌道の被覆、貼り合わせを独立に検算した。
- 自己同型群の決定と非同型性は、Hiss–Malle の表（2001, 2002）を通じて有限単純群の分類に依存する。$L_{112}^{(1)}$ と $L_{112}^{(2)}$ については、Schreier 予想（有限単純群の分類から従う）も一か所で用いる。$L_{112}^{(3)}, \dots, L_{112}^{(14)}$ ではこれを用いない。$L_{112}^{(3)}, \dots, L_{112}^{(14)}$ では、群 $2.\mathrm{Ru}$ の場合を Conway–Wales（Rudvalis）格子を用いて除外する。この格子は $\mathbb{Z}[i]$ 上の階数 28 の格子で、$\mathbb{Z}[i]$-線形な自己同型全体のなす群の中心は $\mu_4$、商は $\mathrm{Ru}$ である（Conway–Wales 1973、Höhn 2026 Thm. 1.2）。除外の議論は第 5 章 Part III にある（未査読）。
- 定理 B の完全性は、次のものに依拠する。
  - 既約の場合に現れる icosian 環（$\mathbb{Q}(\sqrt 5)$ 上の四元数環の極大整環。第 6 章）の類数が 1 であること（Eichler の質量公式、Voight 2021）
  - $W_a^2$ 型の場合に現れる四元数エルミート格子の種（genus）の類数が 8 であること（Gan–Hanke–Yu の質量公式、2001）
  - 軌道の個数などの厳密な計算
  - 残りの各候補格子について、0 でないノルム 8 以下のベクトルを具体的に与え、整数演算で確かめたこと

  Gan–Hanke–Yu の公式をこの種に当てはめる部分と、$W_b^2$ 型の任意の不変格子が判別群の 29-部分の極大全等方部分空間の 231 個の軌道のいずれかから得られることの証明は、本リリースで追加した第 3–5 章（未査読）にある。上のベクトルと、既約な候補のうち 28 個を対にする 14 個の（格子としての）同型写像は [classification/](classification/) にある。$W_b^2$ 型の格子について $\mathrm{Aut}(L) = N(S)$ を示す議論（$2.\mathrm{Ru}$ の除外を含む）は、第 5 章 Part III（定理 5.14、系 5.17。本リリースで追加、未査読）にある。

第1–6章の候補の網羅性から上界15が得られる。定理Aと定理6.7で15個の極値性が成立し、第7章で相互非等長性が従う。独立検算の範囲は [STATUS.md](STATUS.md) に記録した。人間による査読は未了である。

**15 番目の格子.** $L_{112}^{(15)}$ は、$S$ が $\mathbb{Q}^{112}$ に既約に作用する場合に残る唯一の候補である。この既約 $\mathbb{Q}S$-加群を $U_{112}$ と書く。その指標は $2(\chi + \chi^\sigma)$ である。ここで $\chi$, $\chi^\sigma$ は、指標体が $\mathbb{Q}(\sqrt 5)$ である次数 28 の忠実な既約指標で、互いに Galois 共役であり、Schur 指数は 2 である。$U_{112}$ の自己準同型環は、$\mathbb{Q}(\sqrt 5)$ 上の総定値四元数環で有限素点では分岐しないもの（その極大整環が icosian 環）であり、$L_{112}^{(15)}$ は $\mathbb{Z}[(1+\sqrt 5)/2]$ 上の加群になる。

$U_{112}$ の中の $S$ 不変な偶ユニモジュラー格子は、$\mathbb{Z}S$-加群としての同型を除いて 92 個ある。そのうち 64 個は、$S$ のある元の固定部分格子の中にノルム 8 のベクトルをもつ。残る 28 個は、$S$ の外部自己同型を実現する同型写像によって、格子として同型な 2 個ずつの 14 組に分かれる。そのうち 13 組では、格子篩（lattice sieving。G6K, the General Sieve Kernel を使用）でノルム 8 のベクトルが見つかった。これらのベクトルはすべて整数演算で確かめてある。最後の 1 組が、同型を除いて $L_{112}^{(15)}$ である。定理6.7でノルム2・4・6・8を全て排除し、ノルム10の整数証人を検算した。この格子と既知14類との非等長性は第7章に示す。

## 格子の一覧

| 名前 | $\mathbb{Q}S$-加群 | $\lvert \mathrm{Aut} \rvert$ | $\lvert C_{\mathrm{Aut}}(S) \rvert$ | 系列 | 極値性（[STATUS.md](STATUS.md) 参照） |
|---|---|---|---|---|---|
| L112.01（[roiban1344/112-dimensional-extremal-even-unimodular-lattice](https://github.com/roiban1344/112-dimensional-extremal-even-unimodular-lattice) の $L_{112}$） | $W_a^2$ | 1,169,280 | 48 | I | 計算機援用の証明。検証用データ公開済み |
| L112.02 | $W_a^2$ | 292,320 | 12 | I | 計算機援用証明。短殻と貼り合わせを独立検算 |
| L112.03 – L112.06 | $W_b^2$ | 48,720 | 4 | II | 計算機援用証明。完了済み列挙記録を使用 |
| L112.07 – L112.12 | $W_b^2$ | 48,720 | 2 | III | 同上 |
| L112.13, L112.14 | $W_b^2$ | 24,360 | 2 | IV | 同上 |
| L112.15 | $U_{112}$（既約） | $\geq 24{,}360$ | 2（計算） | — | 計算機援用証明（定理6.7） |

$W_a$, $W_b$ は、56 次元の忠実な既約 $\mathbb{Q}S$-加群のうちの 2 つである。$W_a$ の自己準同型環は $\mathbb{Q}(\sqrt{29})$ 上の四元数環で 2 つの無限素点でのみ分岐するもの、$W_b$ の自己準同型環は $\mathbb{Q}$ 上の四元数環で 3 と $\infty$ でのみ分岐するものである。14 個の格子は、G. Nebe の 56 次元 $\mathrm{SL}_2(29)$-格子 $L_{56,2}(\mathfrak{M})$, $L_{56,2}(\tilde{\mathfrak{M}})$, $L_{56,6} = L_{56,2}^{(2)}(\tilde{\mathfrak{M}})$（Nebe 1998, Table I–II。カタログの項目 [L_56b](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/L_56b.html), [L_56c](https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/L_56c.html)）と低階数の四元数エルミート格子とのテンソル積をとり、判別群の 29-部分（位数が 29 のべきである元のなす部分群）で貼り合わせて得られる。

表の「系列」欄は 14 個を次の 4 つに分ける。

- **I**: 型 $W_a^2$ の 2 個。
- **II**: $C_{\mathrm{Aut}}(S) \cong C_2 \times C_2$。$S$ の外部自己同型は実現されない。
- **III**: $C_{\mathrm{Aut}}(S) = \{\pm 1\}$ で、$S$ の外部自己同型が格子の自己同型で実現される。
- **IV**: $\mathrm{Aut}(L) = S$。

格子の名前は、ファイル名と平文では `L112.k`、数式では $L_{112}^{(k)}$ と書く。並べ方の規則と、公開前に使っていた仮の名前は [lattices/NAMES.md](lattices/NAMES.md) にある。

## 検証方法

```
bash check/quick.sh               # 以下をまとめて実行（約 5 分）。走らなかった検査は報告し、成功とは数えない
python3 check/check.py            # 1 分以内、Python 3.11 以上、標準ライブラリのみ: Gram 行列が偶で行列式 1、生成元が自己同型、ハッシュの照合
python3 check/construction.py     # Nebe の L_56,6 を 2 つ直交させた部分格子から L112.03–14 を再構成（1 分以内）
python3 check/group_order.py      # 与えた生成元が生成する群の位数を entry.toml と照合（GAP、約 2 分）
python3 check/faithful.py         # SL_2(29) と記した部分群が SL_2(29) と同型で −1 を含む（GAP、約 2 分）
python3 classification/check.py   # 全型の全候補について、ノルム 8 以下の証人・同型写像・L112.01–15 のいずれかを確認（約 1 分）
python3 check/claims.py           # 主張台帳 docs/claims.tsv：循環がなく、N ≥ 14 と N ≤ 15 が L112.15 の最小ノルムに依存しない
```

これらの検査で確かめられるのは、配布データが偶ユニモジュラー格子を定めること、与えた生成元が格子の自己同型であること、それらが生成する群の位数が表のとおりであることである。これにより自己同型群の位数の下界が得られる。**最小ノルムはこれらの検査では確かめられない。** 最小ノルムを保証するのは検証用データ（[certificates/](certificates/)。L112.01 の公開済みパッケージへの参照と、2026-10-25 に追加した L112.02 および L112.03–L112.14 の未査読のパッケージ）と証明である。詳細は [STATUS.md](STATUS.md) を参照。

## リポジトリの構成

- [STATUS.md](STATUS.md): 証明の各ステップについて、証明済み・計算機援用・計算で確認のみ・未決の区別、文献への依存、既知の不備。
- [lattices/](lattices/): 格子ごとのディレクトリ。Gram 行列、自己同型群の生成元（L112.15 では $S$ の生成元）、Nebe–Sloane のカタログの形式に従った項目。名前の規則は [lattices/NAMES.md](lattices/NAMES.md)。
- [proof/](proof/): 証明（Typst ソース）。現在は第 1–2 章（$\mathbb{Q}S$-加群の決定と、$\mathbb{Q}^{112}$ が 56 次元の加群 2 つの直和に分解する場合）、第 3 章（森田同値による帰着）、第 4 章（$W_a^2$ 型の種）、第 5 章（$W_b^2$ 型）、第 6 章（既約の場合）、第 7 章（自己同型群と非同型性）、列挙についての付録。第 8 章は準備中。
- [classification/](classification/): 全型の候補格子と処分、ノルム 8 以下の整数の証人、対になる候補の間の同型写像。
- [construction/](construction/): 型 $W_b^2$ の 12 個の格子を 56 次元格子 2 つから構成する手順。
- [certificates/](certificates/): 計算機援用部分の検証用データ。L112.01 の公開済みパッケージへの参照、L112.02 と $W_b^2$ の 12 格子のパッケージ（草稿、2026-10-25。大きなファイルはリリース添付としてハッシュのみ記載）、`manifest.json`、$W_b^2$ の証明書の対応表（草稿）。
- [check/](check/): 前節のスクリプト。
- [docs/](docs/): 格子データ（カタログ項目）の書式の説明。
- [history/](history/): 格子が見つかるまでの経緯と、うまくいかなかった方針。
- [DISCLOSURE.md](DISCLOSURE.md): どの道具（AI を含む）が何をしたか、人間が何を確かめたか。
- [CITATION.cff](CITATION.cff), [LICENSE](LICENSE)。

## 関連研究

極値偶ユニモジュラー格子は、80 以下の 8 の倍数のすべての次元（72 次元: Nebe 2012。80 次元: Bachoc–Nebe 1998, Stehlé–Watkins 2010, Watkins 2012）と、88 次元（坂本 2026 の 2 個、Gauvin 2026 の 4 個）で知られている。96 次元と 104 次元では、極値偶ユニモジュラー格子の存在は知られていない。112 次元で最初に構成した格子 $L_{112} =$ L112.01 の論文・検証用データ・Lean による形式化は [roiban1344/112-dimensional-extremal-even-unimodular-lattice](https://github.com/roiban1344/112-dimensional-extremal-even-unimodular-lattice) にある。

## 著者・AI の利用・ライセンス・引用

roiban1344 が作業を指揮し、公開に責任をもつ。探索、証明、コード、文章は Claude（Anthropic）を用いて作成した。主要な計算は、複数のプログラムで相互に検算した（独立性の程度は [STATUS.md](STATUS.md) を参照）。詳細は [DISCLOSURE.md](DISCLOSURE.md) を参照。コードは MIT、文章とデータは CC BY 4.0 で配布する（[LICENSE](LICENSE)）。引用には [CITATION.cff](CITATION.cff) を用い、データ・証明・コードは同じリリース（タグ）のものを組み合わせて用いること。誤りの指摘は issue で歓迎する。

## 参考文献

- M. R. Albrecht, L. Ducas, G. Herold, E. Kirshanova, E. W. Postlethwaite, M. Stevens, *The General Sieve Kernel and new
  records in lattice reduction*, EUROCRYPT 2019, Lecture Notes in Computer Science 11477, Springer, 2019, pp. 717–746. Software: <https://github.com/fplll/g6k>. <https://doi.org/10.1007/978-3-030-17656-3_25>
- C. Bachoc, G. Nebe, *Extremal lattices of minimum 8 related to the Mathieu group $M_{22}$*, J. reine angew. Math. 494
  (1998), 155–171. <https://doi.org/10.1515/crll.1998.004>
- J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, 3rd ed., Grundlehren 290, Springer, 1999.
  <https://doi.org/10.1007/978-1-4757-6568-7>
- J. H. Conway, D. B. Wales, *Construction of the Rudvalis group of order 145,926,144,000*, J. Algebra 27 (1973),
  538–548. <https://doi.org/10.1016/0021-8693(73)90063-X>
- W. T. Gan, J. P. Hanke, J.-K. Yu, *On an exact mass formula of Shimura*, Duke Math. J. 107 (2001), 103–133. <https://doi.org/10.1215/S0012-7094-01-10716-3>
- I. Gauvin, *Even unimodular ideal lattices of rank 88 over $\mathbb{Q}(\zeta_{115})$*, preprint, 2026.
  4 個の格子はカタログの項目 X139, X599, X4049, X4969（下記のカタログを参照）。
- G. Hiss, G. Malle, *Low-dimensional representations of quasi-simple groups*, LMS J. Comput. Math. 4 (2001), 22–63. <https://doi.org/10.1112/S1461157000000796>
- G. Hiss, G. Malle, *Corrigenda: Low-dimensional representations of quasi-simple groups*, LMS J. Comput. Math. 5 (2002),
  95–126. <https://doi.org/10.1112/S1461157000000711>
- G. Höhn, *The Conway–Wales lattice and the Rudvalis and Tits groups*, 2026. <https://arxiv.org/abs/2610.10553>
- C. L. Mallows, A. M. Odlyzko, N. J. A. Sloane, *Upper bounds for modular forms, lattices, and codes*, J. Algebra 36
  (1975), 68–76. <https://doi.org/10.1016/0021-8693(75)90155-6>
- G. Nebe, *Some cyclo-quaternionic lattices*, J. Algebra 199 (1998), 472–498. <https://doi.org/10.1006/jabr.1997.7163>
- G. Nebe, *An even unimodular 72-dimensional lattice of minimum 8*, J. reine angew. Math. 673 (2012), 237–247.
  <https://arxiv.org/abs/1008.2862> <https://doi.org/10.1515/crelle.2011.175>
- G. Nebe, N. J. A. Sloane, *A Catalogue of Lattices*. <https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/>
- R. Sakamoto（坂本）, *Two extremal even unimodular lattices of rank 88*, 2026. <https://arxiv.org/abs/2609.15633>
- C. L. Siegel, *Berechnung von Zetafunktionen an ganzzahligen Stellen*, Nachr. Akad. Wiss. Göttingen Math.-Phys. Kl. II
  1969, 87–102.
- D. Stehlé, M. Watkins, *On the extremality of an 80-dimensional lattice*, Algorithmic Number Theory (ANTS IX), Lecture
  Notes in Computer Science 6197, Springer, 2010, pp. 340–356. <https://doi.org/10.1007/978-3-642-14518-6_27>
- J. Voight, *Quaternion Algebras*, Graduate Texts in Mathematics 288, Springer, 2021. Open access:
  <https://jvoight.github.io/quat.html> <https://doi.org/10.1007/978-3-030-56694-4>
- M. Watkins, *Another 80-dimensional extremal lattice*, J. Théor. Nombres Bordeaux 24 (2012), 237–255. <https://doi.org/10.5802/jtnb.795>
