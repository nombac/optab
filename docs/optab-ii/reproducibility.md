# 計算条件、比較格子と誤差統計

[Optab II 技術資料](README.md) · 論文付録C · 計算版 `b7917ee`

## Test conditions and summary statistics

数値検証では同じ物理モデルで計算法を変え、外部比較では各参照表に合わせた元素組成と温度・密度を用いる。

各文書の数表では温度はK、圧力はbar、数密度は$\mathrm{cm^{-3}}$、質量密度は$\mathrm{g\,cm^{-3}}$、$u$は$\mathrm{erg\,g^{-1}}$、$c_V$は$\mathrm{erg\,g^{-1}\,K^{-1}}$、不透明度は$\mathrm{cm^2\,g^{-1}}$で示す。熱力学の式はcgsで評価する。差の符号は、特記しない限り変更後を変更前で割って1を引いた値に従う。

表 [比較条件](reproducibility.md#tests)に各試験の条件、表 [誤差統計](reproducibility.md#results)に差の分布を示す。ÆSOPUSとの比較では金属の対水素数比とHeの質量比$Y/X$を保ち、両準位モデルの全1273点で目標密度との相対差を$3.0\times10^{-8}$未満に抑え、採用した全過程を再計算した。OPCDとの比較での目標密度との最大相対差は$5.18\times10^{-7}$であった。

### tests

Mixtures, grid coverage and constraints for the reference calculation, numerical tests and external comparisons.

| Calculation | Mixture | Elements | Points | $\log T$ | Pressure or density | Quantities held fixed or derived |
| --- | --- | --- | --- | --- | --- | --- |
| Reference | A09 | 27 | 861 | $2.5$--$7.5$ | log P $-10$ to $0$ | 同じ組成から熱力学量と不透明度を計算 |
| H I cutoff | A09 | 27 | 101 | $4.0$--$4.5$ | log P $0$ | 各下限で再平衡。40・11準位で非理想性を診断 |
| Finite differences | A09 | 79 | 441 | $2.5$--$7.5$ | log P $-10$ to $3$ | 3859化学種。摂動点で平衡を再計算 |
| Pure hydrogen | H | 1 | 66 | $2.5$--$6.5$ | log P $-4,\ 0$ | 33温度、2圧力。Saha式と照合 |
| Spectral resolution | A09 | 27 | 3 | $3.5,\ 4.25,\ 6.5$ | log P $0$ | 格子、線翼、弱線選別を個別に変更 |
| TOPbase | A09 | 27 | 3 | $3.5,\ 4.25,\ 6.5$ | log P $0$ | 励起項の規格化のみ変更 |
| Molecular cutoff | GS98 | 17 | 21 | $4$ | log P $-10$ to $3$ | 同温度で両処方を比較。不透明度は3圧力 |
| FreeEOS | A09 | 20 | 1521 | $3.3$--$7.5$ | log ρ $-13.64$ to $-4.85$ | 各準位モデルの密度で照合。放射を除く |
| ÆSOPUS 2.0 | GS98 | 83 | 1273 | $3.2$--$4.5$ | log ρ $-16.40$ to $-3.50$ | Br、Kr、I、Xeを含む4041化学種 |
| OPCD 3.3 | GS98 | 17 | 1739 | $3.5$--$8.0$ | log ρ $-20.12$ to $5.79$ | 電子密度は独立に計算。図の座標はOPCD値 |
| Extra lines | GS98 | 17 | 227 | $6.0$--$7.85$ | log ρ $-8.21$ to $-2.21$ | 組成を固定し、線の有無と規格化を別々に比較 |
| Molecular line removal | GS98 | 17 | 25 | $3.50$--$3.75$ | log ρ $-16.53$ to $-4.38$ | 分子種別に吸収線を除外 |
| Fe and Ni lines | GS98 | 17 | 62 | $5.30$--$5.50$ | log ρ $-10.71$ to $-4.70$ | 組成を固定し、候補線による$\kappa_{\mathrm{R}},\kappa_{\mathrm{P}}$の変化を評価 |
| Spectral resolution | GS98 | 17 | 62 | $5.30$--$5.50$ | log ρ $-10.71$ to $-4.70$ | 標準線表で波数区間数を変更 |
| Screening sensitivity | GS98 | 17 | 240 | $6.00$--$7.85$ | log ρ $-8.21$ to $-2.21$ | 閾値により211、227、240点を選択 |

A09とGS98はそれぞれ[Asplund et al. (2009)](https://doi.org/10.1146/annurev.astro.46.060407.145222)と[Grevesse & Sauval (1998)](https://doi.org/10.1023/a:1005161325181)に基づく元素組成。温度はK。第6列は最初の7行が$\log(P/{\rm bar})$、以降が$\log(\rho/{\rm g\,cm^{-3}})$で、FreeEOSの密度範囲は中性水素11準位の場合を示す。点数は各試験の基準状態の数であり、摂動点や同一状態での設定変更を含まない。OPCDに続く各行はその1739点の部分集合で、一部の試験で同じ点を用いた。

### results

Numerical verification and differences from external tables for the 11-level hydrogen model.

| Test | Sample | Points | Quantity | Median (%) | 95th percentile (%) | Maximum (%) |
| --- | --- | --- | --- | --- | --- | --- |
| Finite differences | All | 441 | $u$ | $1.39\times10^{-8}$ | $6.78\times10^{-8}$ | $5.76\times10^{-7}$ |
|  |  |  | $c_V$ | $8.75\times10^{-8}$ | $7.43\times10^{-6}$ | $3.26\times10^{-5}$ |
|  |  |  | $\Gamma_1$ | $3.13\times10^{-8}$ | $9.68\times10^{-7}$ | $8.20\times10^{-6}$ |
| FreeEOS | All | 1521 | $u$ | 0.0221 | 0.342 | 1.79 |
|  |  |  | $c_V$ | 0.0869 | 0.659 | 3.68 |
|  |  |  | $\Gamma_1$ | 0.0277 | 0.231 | 1.29 |
| ÆSOPUS 2.0 | All | 1273 | $\kappa_{\mathrm{R}}$ | 9.32 | 87.51 | 91.93 |
|  | $\log T\geq4.2,\ \log R\geq-1$ | 35 | $\kappa_{\mathrm{R}}$ | 58.36 | 88.68 | 91.93 |
| OPCD 3.3 | All | 1739 | $\kappa_{\mathrm{R}}$ | 16.45 | 95.62 | 183.76 |
|  |  |  | $\kappa_{\mathrm{P}}$ | 11.67 | 98.07 | 99.97 |
|  | Below caution thresholds | 1002 | $\kappa_{\mathrm{R}}$ | 2.99 | 51.82 | 183.76 |
|  |  |  | $\kappa_{\mathrm{P}}$ | 5.20 | 35.17 | 76.61 |
|  | Caution region | 737 | $\kappa_{\mathrm{R}}$ | 75.24 | 97.33 | 99.46 |
|  |  |  | $\kappa_{\mathrm{P}}$ | 65.90 | 99.17 | 99.97 |
|  | In domain, threshold exceeded | 193 | $\kappa_{\mathrm{R}}$ | 55.88 | 79.94 | 87.54 |
|  |  |  | $\kappa_{\mathrm{P}}$ | 23.53 | 72.59 | 86.00 |
|  | Outside diagnostic domain | 544 | $\kappa_{\mathrm{R}}$ | 85.02 | 97.82 | 99.46 |
|  |  |  | $\kappa_{\mathrm{P}}$ | 85.51 | 99.35 | 99.97 |

差の統計量は全て百分率で示す。数値微分は第3節の$100|X_{\rm FD}/X_{\rm analytic}-1|$、外部比較は$100|X_{\rm Optab}/X_{\rm ref}-1|$を各点等重みで集計した。FreeEOSの$u$は分子状水素基準。OPCDの分類は11準位での診断による。末尾の2群は注意域の内訳で、圧力変化を評価できない点は他の条件にも該当する場合を含めて最後の群にまとめた。

## 基準版と再計算の手順

1. [計算版のソース](https://github.com/nombac/optab/tree/b7917ee3f46d591ac8b507ed147073ac6be1766a)を用意し、[データ変換](https://github.com/nombac/optab/tree/b7917ee3f46d591ac8b507ed147073ac6be1766a/database/README.md)、[EOS](https://github.com/nombac/optab/tree/b7917ee3f46d591ac8b507ed147073ac6be1766a/eos/README.md)、[標準サンプル](https://github.com/nombac/optab/tree/b7917ee3f46d591ac8b507ed147073ac6be1766a/sample/README.md)の順に設定を確認する。追加152イオンの出典は [sources.csv](https://github.com/nombac/optab/tree/b7917ee3f46d591ac8b507ed147073ac6be1766a/database/CHIANTI_APAP/sources.csv) に記録されている。
2. 標準計算は太陽組成27元素、41温度×21圧力。温度と圧力の常用対数の刻みはそれぞれ0.125と0.5。凝縮と衝突誘起吸収は含めず、2温度平均の放射温度は6000 Kとする。比較では上表の元素組成・格子へ切り替える。
3. ÆSOPUS比較だけは79元素に Br、Kr、I、Xe を加える差分 `83.patch` を適用した。79元素の前処理で原子番号59以上の123件にNISTの基底統計重みの欠損があり、79・83元素の計算で欠損イオンを警告付きで除いた。計算時に入力166ファイルをSHA-256で照合した。
4. 各処理で共通のボルツマン定数 $1.380649\times10^{-16}$ erg K$^{-1}$、質量換算 $1.660538921\times10^{-24}$ g を使う。40準位と11準位、追加線ありとなしはそれぞれ同じ状態の組で比べる。[比較点の選別](nonideal-diagnostics.md)を変えた集計と区別する。
5. 平衡ソルバの入力が同じ差分検証と、外部モデルとの差を別々に集計する。前者は解析微分の実装試験であり、後者には物理モデルの違いも含まれる。

この資料には集計値と比較手順を収録した。比較専用の差分ファイル・入力一式、外部表、保存済み組成、診断・作図スクリプトは同梱していない。標準サンプルだけでは外部比較を完全には再現できない。
