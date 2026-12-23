# 中性水素の準位選択と定圧・定密度試験

[Optab II 技術資料](README.md) · 論文付録B、本文4.1–4.2 · 計算版 `b7917ee`

## Hydrogen populations at fixed pressure

一定圧力では中性水素の減少を分配関数の低下と密度変化が上回り、単位質量当たりの低励起準位の占有数が増える場合がある。

標準27元素の$\log T=4.25$、1 barで、中性水素の準位数を40から11に変えると、$n_{\rm HI}/(\rho U_{\rm HI})$は$2.24476\times10^{22}$から$3.86930\times10^{22} {\rm g}^{-1}$となる。Kuruczの`gfall`のH I線1204本のうち下準位の条件を満たすのは834本、さらに$gf>0$を満たすのは823本である。上準位だけが上限を超える線も残すため、この選別は準位溶解を表さない。

この点での$\kappa_{\mathrm{P}}$の各過程の寄与率は$100(\kappa_{{\rm P},j}^{11}-\kappa_{{\rm P},j}^{40})/(\kappa_{\rm P}^{11}-\kappa_{\rm P}^{40})$とする。分母は$70\,394.92 {\rm cm^2\,g^{-1}}$、H I線、H I光電離、陽子自由自由吸収の増分は順に$66\,092.69$、$3975.84$、$284.04 {\rm cm^2\,g^{-1}}$である。H Iの基底占有率$2/U_{\rm H}$はVernerの光電離とRayleigh散乱に使うが、散乱は$\kappa_{\mathrm{P}}$に含めない。H$^-$の光脱離には電子圧と基底状態のH I数密度の積を用いる平衡近似を採用した。

図 [水素の電離](hydrogen-cutoff-sensitivity.md#hydrogen)では標準27元素、1 barで$\log T=4.0$--4.5を0.005刻みで調べた。$17\,783$ Kで40準位から11準位に変えると、$U_{\rm HI}$は8.31から2.18に低下し、水素原子核当たりの陽子数は0.577から0.809へ増加する。$u$は2.95\%減少し、$c_V$は45.39\%増加し、$\Gamma_1$は1.181から1.254に上昇する。$17\,783$ Kでの$c_V$の増加には部分電離域の移動が関係する。格子上のピークは14\,125から15\,311 Kへ移り、最大値は$1.838\times10^9$から$1.574\times10^9 {\rm erg\,g^{-1}\,K^{-1}}$へ14.4\%低下した。$\Gamma_1$の最小値は1.069から1.188に上昇した。
両モデルとも注意基準を下回る$13\,183$ Kでも、40準位から11準位に変えると$\Gamma_1$は9.31\%、$\kappa_{\mathrm{R}}$は11.30\%、$\kappa_{\mathrm{P}}$は12.05\%増加する。一方、$c_V$は29.90\%減少する。比熱のピークが高温側に移るため、ピークの低温側と高温側で変化の符号が異なる。

### hydrogen

[水素の電離（PDF）](figures/hydrogen.pdf)

Hydrogen ionisation, heat capacity, first adiabatic exponent and mean opacities at an initial gas pressure of 1 bar for 101 temperatures. The bottom panel shows the pressure response to H I occupation probabilities at fixed temperature and at the initial density of each model. The dash-dotted line marks the 1\% threshold. Both models fall below all caution thresholds at $\log T=4.12$. At $\log T=4.25$ (dots), only the 40-level model lies in the caution region.

## Cutoff sensitivity and comparison at fixed density

密度を固定しても準位制限の効果は残るが、FreeEOSとの差を最小にする下限は比熱と断熱指数で異なる。

20元素の試験ではFreeEOS 3.0.0のEOS1で放射を除外し、Optabの$u$に$1.5804338339411\times10^{12} {\rm erg\,g^{-1}}$を加えて分子状水素基準にそろえた [Irwin (2012)](https://ascl.net/1211.002)。表 [下限の変更](hydrogen-cutoff-sensitivity.md#cut)では各処方の1 barでの密度を用いる。$c_V$と$\Gamma_1$で差を最小にする下限は異なる。別途$\log T=4.05$--4.35の0.05刻みの7点で11準位・1 barの密度に固定し、40準位側の圧力を反復して相対密度差を$4.45\times10^{-15}$以下とした。

### cut

Cutoff sensitivity at 1 bar and $\log T=4.25$ for 20 elements. $x$ is the number of protons per hydrogen nucleus. $c_V$ is in $\mathrm{erg\,g^{-1}\,K^{-1}}$. Signed differences from FreeEOS use the density of each row and are given in percent.

| Lower limit | $n_{\max}$ | $x$ | $c_V$ | $\Gamma_1$ | $\Delta c_V$ | $\Delta\Gamma_1$ |
| --- | --- | --- | --- | --- | --- | --- |
| 制限追加なし | $40$ | $0.57673$ | $6.85634\times10^{8}$ | $1.18063$ | $-33.040$ | $-5.993$ |
| 0.05 eV | $16$ | $0.79084$ | $9.73992\times10^{8}$ | $1.24390$ | $-1.249$ | $-1.263$ |
| 0.10 eV | $11$ | $0.80878$ | $9.96859\times10^{8}$ | $1.25440$ | $+1.379$ | $-0.455$ |
| 0.20 eV | $8$ | $0.81476$ | $1.00446\times10^{9}$ | $1.25804$ | $+2.255$ | $-0.174$ |

## Sensitivity of mean opacities to the H I cutoff

1 barで束縛エネルギーの下限を0.10 eVの半分または2倍に変えても、両平均不透明度の変化は試験範囲で3.5%以内に収まる。

標準27元素で1 barの101点を用い、各下限で平衡を解き直した。EOSとKuruczの吸収下準位には同じ制限を課した。TOPbaseのH Iは基底項を含む55項で$n\leq10$までを収録する。0.20 eVの試験では$n=9,10$の19項を除き、残る36項のうち基底項にはVernerの断面積を用いた。0.05、0.10 eVでは収録された励起項を全て使った。
図 [不透明度の感度](hydrogen-cutoff-sensitivity.md#cutoffs)で0.10 eVからの最大絶対変化率は、0.05 eVで$\kappa_{\mathrm{R}}$が3.05\%、$\kappa_{\mathrm{P}}$が3.49\%、0.20 eVでそれぞれ1.03\%、1.16\%である。

### cutoffs

[不透明度の感度（PDF）](figures/cutoffs.pdf)

Mean opacities at 1 bar for three minimum H I binding energies (top) and signed changes relative to 0.10 eV (bottom). Dots mark $\log T=4.25$.
