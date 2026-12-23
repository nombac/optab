# 高電離イオン152種の追加と規格化試験

[Optab II 技術資料](README.md) · 論文付録B、D、本文4.3 · 計算版 `b7917ee`

## Fixed composition and population normalisation

追加線によるPlanck平均の改善幅は、同じイオン数密度をどの分配関数で準位に配分するかに依存する。

GS98の17元素、449化学種の11準位モデルで$\log T=6.00$--7.85、OPCDの$\log n_e=15.5$--21.5にある基準未満の227点を比較した。表 [追加線](supplementary-ion-lines.md#ions)は[非理想性の診断](nonideal-diagnostics.md)の分類に従い、両モデルで基準未満の118点と11準位でのみ基準未満の109点に分ける。線の有無を比較する際は両群とも11準位の組成を使った。

### ions

Absolute percentage differences from OPCD before and after adding lines. The ratio is the median of the individual on/off ratios. The last column counts states closer to OPCD.

| Subset | Mean opacity | Average (%) | Median (%) | Ratio | Improved |
| --- | --- | --- | --- | --- | --- |
| All | Rosseland | $3.89\to2.81$ | $1.54\to1.35$ | 1.00143 | 109/227 |
|  | Planck | $77.55\to11.33$ | $88.28\to8.64$ | 9.06031 | 207/227 |
| Common | Rosseland | $1.85\to1.30$ | $0.97\to0.76$ | 1.00111 | 53/118 |
|  | Planck | $87.83\to8.55$ | $94.89\to6.51$ | 18.55273 | 115/118 |
| Additional | Rosseland | $6.09\to4.45$ | $2.87\to2.61$ | 1.00199 | 56/109 |
|  | Planck | $66.41\to14.35$ | $77.76\to13.25$ | 5.02932 | 92/109 |

追加線のうち、この組成で$\kappa_{\mathrm{P}}$に寄与したのは97イオンである。各点で各イオンの寄与を$\kappa_{\mathrm{P}}^{\rm on}-\kappa_{\mathrm{P}}^{\rm off}$で割って平均すると、鉄全体の寄与率は共通118点で66.38\%、追加109点で59.55\%となる。全227点で上位3イオンに続くのはFe XXV（6.73\%）、Si XIV（6.48\%）、S XVI（4.82\%）である。
各点で追加線による$\kappa_{\mathrm{P}}$の増分をイオン別に分け、各イオンの寄与率を227点で等重みで平均した。鉄全体の寄与率は63.10\%である。上位3イオンはFe XXVI、Fe XXIV、O VIIIで、寄与率は順に26.98\%、14.54\%、9.01\%となる。

標準計算では各イオンの全束縛準位の分配関数$U_{\rm line}$で規格化し、準位数密度の和を平衡解の$n_i$に合わせる。EOSではS VI、Cl VIに`gfgam`、他の150イオンにNISTを用いる。線表の全束縛準位を$U_{\rm EOS}$で規格化すると、準位数密度の和が$n_i U_{\rm line}/U_{\rm EOS}$となる。表 [分配関数比](supplementary-ion-lines.md#qion)に両分配関数の比を示す。したがって、組成と遷移データを固定して分母だけを替えると、各イオンの線吸収はこの比だけ変化する。

線表規格化を基準とする絶対変化率の中央値と最大値は、227点で$\kappa_{\mathrm{R}}$が0.0153\%、0.483\%、$\kappa_{\mathrm{P}}$が9.62\%、35.05\%であった。$\kappa_{\mathrm{P}}$の低下が最大となる$\log T=6.75$、$\log(n_e/{\rm cm}^{-3})=21$（OPCD）では、水素様のO VIII、Si XIV、Ne X、Mg XIIがそれぞれ14.35、8.14、6.39、6.14パーセントポイントの低下に寄与した。表 [規格化](supplementary-ion-lines.md#normtest)に示すように、全体での$\kappa_{\mathrm{P}}$の平均絶対百分率差の縮小は追加109点での改善による。

### qion

Level counts and $U_{\rm line}/U_{\rm EOS}$ for selected iron and hydrogen-like ions.

| Ion | EOS/line levels | $\log T=6$ | 6.5 | 7 |
| --- | --- | --- | --- | --- |
| Fe XVIII | 70/336 | $1.0025$ | $2.8295$ | $5.0932$ |
| Fe XIX | 63/630 | $0.9999$ | $2.6342$ | $8.4613$ |
| Fe XX | 62/725 | $0.9958$ | $1.9895$ | $9.0643$ |
| O VIII | 148/25 | $0.9731$ | $0.1292$ | $0.0897$ |
| Ne X | 148/36 | $0.9999$ | $0.3095$ | $0.1500$ |
| Mg XII | 127/25 | $1.0000$ | $0.7328$ | $0.1306$ |
| Si XIV | 127/25 | $1.0000$ | $0.9711$ | $0.1546$ |

### normtest

Mean absolute percentage differences from OPCD with the extra lines included. Arrows show the change from $U_{\rm line}$ to $U_{\rm EOS}$ at fixed composition. The last column counts states where $\kappa_{\mathrm{P}}$ moves closer to OPCD.

| Subset | $\kappa_{\mathrm{R}}$ (\%) | $\kappa_{\mathrm{P}}$ (\%) | Closer ($\kappa_{\mathrm{P}}$) |
| --- | --- | --- | --- |
| All | $2.813\to2.794$ | $11.33\to7.98$ | 121/227 |
| Common | $1.300\to1.297$ | $8.55\to10.59$ | 41/118 |
| Additional | $4.452\to4.414$ | $14.35\to5.15$ | 80/109 |
