# 水素分子・分子イオンの回転振動準位と平衡定数

[Optab II 技術資料](README.md) · 論文付録B · 計算版 `b7917ee`

## Rovibrational levels and molecular equilibrium constants

$\mathrm{H}_2$と$\mathrm{H}_2^+$では同じ回転振動準位を平衡定数と熱力学量の計算に用い、$10\,000$ Kでの一律打ち切りを避ける。

電子基底状態の回転振動準位に対し、$E_{vJ}$を最低準位からの励起エネルギーとし、

$$
Q_s(T)=g_{{\rm el},s}\sum_{v,J}(2J+1)w_J\exp[-E_{vJ}/(k_{\rm B}T)],
 \qquad w_J=\begin{cases}1/4 & J\ {\rm even},\\3/4 & J\ {\rm odd}\end{cases}
$$

とする。$J$は電子スピンを除く回転量子数で、核スピン重率を規格化し、オルト・パラの熱平衡を仮定する。電子縮退度は$\mathrm{H}_2$で1、$\mathrm{H}_2^+$で2である。

$\mathrm{H}_2$には[Popovas & Jørgensen (2016)](https://doi.org/10.1051/0004-6361/201527209)の表A.1の基底状態のDunham係数を用いる。$x=v+1/2$と$y=J(J+1)$の多項式から$(0,0)$の値を引いて励起波数を得る。解離限界$D_0/(hc)=36118.0696 {\rm cm}^{-1}$を超える前、または回転準位の間隔が非正となる前で打ち切る。$v=0,\ldots,15$の各系列で$J=0$から順に上限$(31,30,28,27,25,23,22,20,18,16,14,12,10,7,3,0)$までの302準位を用いる。

$\mathrm{H}_2^+$では[Fernández & Garcia (2021)](https://doi.org/10.5281/zenodo.5044229)の電子エネルギー曲線（`discurves/0_0_1.dat`）を7次スプラインで補間する。原子単位で核間距離を$r$、陽子質量を$m_p=1836.152$とし、$\mathrm{H}+\mathrm{H}^+$をエネルギーの原点として

$$
H_J=-\frac{1}{m_p}\frac{d^2}{dr^2}+E_{\rm el}(r)+\frac1r+\frac12+\frac{J(J+1)}{m_pr^2}
$$

の負の固有値を求める。区間$0.1\le r\le100$の両端で動径波動関数をゼロとし、格子幅$0.02/2^j$（$j=0,1,2,3$）の中心差分とRichardson外挿で束縛エネルギーを求めた。最低準位の束縛エネルギーは$D_+/(hc)\simeq21375.93 {\rm cm}^{-1}$である。[Zammit et al. (2017)](https://doi.org/10.3847/1538-4357/aa9712)の表3と423組の量子数が一致し、表4の8温度で分配関数が掲載精度（小数第1位）まで一致した。

$U_{\rm H}$を中性水素の内部分配関数、$I$を電離エネルギー、$\mu$をHと陽子の換算質量とする。$2\mathrm{H}\rightleftharpoons\mathrm{H}_2$と$2\mathrm{H}\rightleftharpoons\mathrm{H}_2^++e^-$に対する無次元圧力平衡定数は、$p^\circ=1$ barとして

$$
\begin{aligned}
K_{p,0}&=\frac{p^\circ}{k_{\rm B}T}\left(\frac{h^2}{\pi m_{\rm H}k_{\rm B}T}\right)^{3/2}
 \frac{Q_{\mathrm{H}_2}}{U_{\rm H}^2}\exp\left(\frac{D_0}{k_{\rm B}T}\right),\\
 K_{p,+}&=2\left(\frac{m_e}{\mu}\right)^{3/2}\frac{Q_{\mathrm{H}_2^+}}{U_{\rm H}^2}
 \exp\left(\frac{D_+-I}{k_{\rm B}T}\right).
\end{aligned}
$$

後者の係数2は自由電子のスピンに由来する。両分子とも全温度で同じ有限和を用いるため、電子励起状態や解離限界より上の状態は含まない。
