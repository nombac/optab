# 非理想性の診断と閾値への感度

[Optab II 技術資料](README.md) · 論文付録D · 計算版 `b7917ee`

## Screening criteria

電子縮退、クーロン結合、排除体積の指標と準位溶解の診断条件を組み合わせて注意域を定める。

OPCD格子の診断はGS98組成（$X=0.70,Z=0.02$）の1739点で行った。$n$を全粒子数密度とし、Gaussian cgs単位系で

$$
\lambda_e=\frac{h}{\sqrt{2\pi m_e k_{\rm B}T}},\qquad
 \Gamma_e=\frac{e^2}{k_{\rm B}T}\left(\frac{4\pi n_e}{3}\right)^{1/3},\qquad
 b=\frac{1}{2n}\sum_{i,j} n_i n_j\frac{4\pi}{3}(r_i+r_j)^3
$$

を評価する。$b$は中性粒子の排除体積による圧力補正の目安で、H、He、$\mathrm{H}_2$の半径を順に0.529、0.50、1.45 Åとした。縮退と結合の指標には0.1、圧力の相対変化には1\%を本研究の注意基準として用いる。

## Sensitivity to hydrogen level dissolution

温度と質量密度を固定し、水素の高励起準位が周囲の粒子によって溶解した場合の圧力変化を見積もる。

残したH Iの主量子数$m$に対し、束縛エネルギーを$\chi_m$として荷電粒子による占有確率を次の近似で評価した [Hummer & Mihalas (1988)](https://doi.org/10.1086/166600)、[Nayfonov et al. (1999)](https://doi.org/10.1086/307972)。

$$
\begin{aligned}
a&=0.09\,n_e^{1/6}T^{-1/2},\quad X_a=(1+a)^{3.15},\quad
 K_m=\begin{cases}1&m\leq3,\\16m/[3(m+1)^2]&m>3,\end{cases}\\
 \beta_m&=\left(\frac{3}{4\pi n_e}\right)^{2/3}\frac{K_m\chi_m^2}{4e^4},\qquad
 f_m=\frac{0.1402 X_a\beta_m^3}{1+0.1285 X_a\beta_m^{3/2}},\quad w_m^{\rm c}=\frac{f_m}{1+f_m}.
\end{aligned}
$$

$a$では$n_e$を$\mathrm{cm^{-3}}$、$T$をKで与える。中性粒子による占有確率は

$$
w_{m\ell}^{\rm n}=\exp\left[-\frac{4\pi}{3}\sum_j n_j(r_{m\ell}+r_j)^3\right],
 \qquad r_{m\ell}=\frac{a_0}{2}[3m^2-\ell(\ell+1)]\quad(m>1)
$$

とし、基底半径と摂動粒子Hの半径にはBohr半径$a_0$を用いる。準位和の各項に$w_m^{\rm c}\sum_{\ell=0}^{m-1}(2\ell+1)w_{m\ell}^{\rm n}/m^2$を掛け、固定$T,\rho$で元素保存と電荷中性を満たす組成と占有確率が整合するまで反復した。粒子数密度の変化から$\Delta P/P=n_{\rm new}/n-1$を求める。この診断では自由エネルギーの非理想項を含むEOSや不透明度の再計算は行わない。

図 [水素の電離](hydrogen-cutoff-sensitivity.md#hydrogen)では、標準27元素、初期圧力1 barの101温度で、各モデルの初期密度を保って上記の診断を行った。全点で診断が可能で、縮退、クーロン結合、排除体積は全て閾値未満であった。40準位で$|\Delta P/P|$が1\%以上となるのは格子上で$\log T=4.125$--$4.500$の76点で、最大値は14.95\%である。11準位では最大0.480\%で全点が基準未満であった。$\log T=4.25$で占有確率を含むH I分配関数と初期値の比は40準位で0.246、11準位で0.937となる。診断による圧力変化は各モデルの初期状態から測った。

## Classification of the OPCD grid

水素の準位選択で注意域の分類が変わるため、両モデルに共通する点と分類が変わる点を分けて比較する。

複数の条件を満たす点は次の順で最初の該当条件に分類した。括弧内は40準位、11準位の順の点数である。電子縮退$n_e\lambda_e^3/2\ge0.1$（46、49）、排除体積$b\ge0.01$（402、326）、$\rho>0.01 {\rm g\,cm^{-3}}$（43、116）、$a>0.8$などQ-MHD近似の範囲外（58、58）、$|\Delta P/P|\ge0.01$（411、175）、$\Gamma_e\ge0.1$（8、13）の順とした。各モデルで圧力感度を評価できない544点は、それ以前の条件に該当した点も含めて注意域に数えた。
両モデルでOPCDの全1739点の温度と質量密度に合わせて平衡と不透明度を求めた。基準未満の1002点中$\log T\geq6$の227点は、両モデル共通の771点から118点、注意域から移った231点から109点を含む。
表 [分類](nonideal-diagnostics.md#groups)では各群の格子点を固定して両モデルを比較した。注意域から外れた231点の$|\Delta P/P|$の中央値は5.019\%から0.1267\%に低下した。除外した準位は診断にも寄与しない。表 [誤差統計](reproducibility.md#results)の分類には11準位の結果を用いた。

### groups

Absolute percentage differences from OPCD on fixed subsets. Arrows indicate the change from 40 to 11 H I levels.

| Classification (points) | Quantity | Median | P90 | P95 |
| --- | --- | --- | --- | --- |
| 未満から未満 (771) | $\kappa_{\mathrm{R}}$ | $2.125\to2.114$ | $27.221\to27.095$ | $46.396\to46.277$ |
|  | $\kappa_{\mathrm{P}}$ | $4.732\to4.728$ | $19.220\to19.567$ | $32.425\to32.427$ |
| 注意から未満 (231) | $\kappa_{\mathrm{R}}$ | $25.759\to14.076$ | $64.823\to47.269$ | $72.829\to63.420$ |
|  | $\kappa_{\mathrm{P}}$ | $9.284\to8.192$ | $29.439\to26.020$ | $40.683\to37.089$ |
| 注意から注意 (737) | $\kappa_{\mathrm{R}}$ | $88.754\to75.237$ | $97.850\to96.001$ | $98.730\to97.331$ |
|  | $\kappa_{\mathrm{P}}$ | $86.323\to65.904$ | $98.817\to98.447$ | $99.277\to99.166$ |

## Sensitivity to the screening thresholds

注意基準の閾値を変えても、基準未満でのOPCDとの差の中央値と高温での追加線によるPlanck平均の改善は大きく変わらない。

11準位モデルの組成と不透明度を固定し、電子縮退、クーロン結合、排除体積、圧力変化の閾値に独立に0.5、1、2を掛けた（表 [閾値](nonideal-diagnostics.md#thresholds)）。圧力変化を評価できない544点（密度上限超過486点、残るQ-MHD近似の範囲外58点）は常に注意域に含めた。

### thresholds

Median absolute percentage differences from OPCD below the thresholds. The last row gives column ranges.

| Thresholds | Points | $\kappa_{\mathrm{R}}$ (\%) | $\kappa_{\mathrm{P}}$ (\%) |
| --- | --- | --- | --- |
| All halved | 942 | 2.65 | 5.29 |
| Reference | 1002 | 2.99 | 5.20 |
| All doubled | 1053 | 3.28 | 5.22 |
| 81 combinations | 942--1053 | 2.65--3.28 | 5.15--5.61 |

閾値を単独で半減すると、基準未満の点数は圧力変化で36、クーロン結合で30、排除体積で1、電子縮退で0減った。密度上限のみを$0.001 {\rm g\,cm^{-3}}$にすると中央値は順に3.01\%、4.94\%、初期・最終の$a$上限のみを0.4にすると2.75\%、5.36\%となった。$\log T=5.30$--$5.50$では表の最初の3条件で基準未満の58、62、64点全てで$\kappa_{\mathrm{R}}$が過小となり、符号付き差の中央値は順に$-45.16$、$-44.57$、$-45.54$\%であった。

## Sensitivity of the high-temperature line comparison.

$\log T\geq6$では81通りの判定によって選ばれた点の集合は3通りで、$|\Delta P/P|$の閾値だけで決まった。組成と吸収の計算条件は第4.3節と同じである。閾値を変えると集計対象が変わる。表 [閾値](nonideal-diagnostics.md#thresholds)の全温度域での中央値とは区別し、ここでは各点の絶対百分率差を等重みで平均した。

### hotcuts

Mean absolute percentage differences from OPCD at $\log T\geq6$. Arrows indicate the change from excluding to including the lines of 152 ions. The counts give the number of states closer to OPCD after adding the lines.

| $\vert \Delta P/P\vert$ threshold | States | $\kappa_{\mathrm{R}}$ (\%) | Closer | $\kappa_{\mathrm{P}}$ (\%) | Closer |
| --- | --- | --- | --- | --- | --- |
| 0.5\% | 211 | $3.30\to2.39$ | 95 | $77.64\to10.94$ | 191 |
| 1.0\% | 227 | $3.89\to2.81$ | 109 | $77.55\to11.33$ | 207 |
| 2.0\% | 240 | $4.46\to3.28$ | 122 | $77.24\to11.90$ | 220 |

閾値を1\%から2\%に緩めたときに加わる13点では、線の追加により全点で両平均がOPCDに近づいた。平均絶対百分率差は$\kappa_{\mathrm{R}}$で14.50\%から11.45\%、$\kappa_{\mathrm{P}}$で71.88\%から21.79\%に縮小した。ただし、13点全てで$\kappa_{\mathrm{R}}$はOPCDを下回ったままで、$\kappa_{\mathrm{P}}$は過小から過大に転じた。$\kappa_{\mathrm{P}}$の最大超過は$\log T=6.80$、OPCDの$\log n_e=21.5$で38.97\%であった。
