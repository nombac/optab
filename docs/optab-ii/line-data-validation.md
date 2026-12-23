# 線表の選択、遷移確率と自然幅の検査

[Optab II 技術資料](README.md) · 論文付録B · 計算版 `b7917ee`

## Opacity data and line profiles

化学種の数密度はEOSから受け取り、各吸収過程で用いる準位集合と線幅をデータ源ごとに定める。

### sources

Data sources, population normalisation and line broadening in the reference calculation.

| Source | Application | Level selection and normalisation | Lorentz width |
| --- | --- | --- | --- |
| NIST, Kurucz `gfgam` | 原子・イオンの電離平衡 | 199種を収録する`gfgam`を優先し、他はNIST。H IはNISTの$n\leq11$、H$^-$は$U=1$ | --- |
| $\mathrm{H}_2$, $\mathrm{H}_2^+$の準位和 | 分子の平衡定数 | 電子基底状態の回転振動準位（各302、423準位） | --- |
| Verner | 基底項の光電離 | NISTの基底項占有率 | --- |
| TOPbase（183組） | 励起項の光電離 | TOPbaseの$g,E$とEOSの$U_i$。H Iの初期状態は$n=2$--10 | --- |
| Kurucz `gfall08oct17`, `gfpred26apr18` | 原子吸収線 | `gfgam`またはNISTの準位和。H Iは下準位を$n\leq11$に制限 | 自然幅、Stark幅、van der Waals幅 |
| CHIANTI, APAP | 高電離イオンの吸収線（26種、126種） | 計2,918,633線。各線表の全束縛準位の和。イオン総数密度はEOSから取得 | 自然幅のみ |
| HITRAN, HITEMP | 分子吸収線（115種、40種） | 計492,381,404線。同位体種別の分配関数。各同位体種に一つの線表を使用 | 古典的自然幅、空気幅、自己幅 |

All line profiles include thermal Doppler broadening. The HITEMP releases are 2010 (H$_2$O), 2019 (N$_2$O, CO, NO, NO$_2$), 2020 (CH$_4$, OH) and 2024 (CO$_2$). HITRAN files are identified by their individual checksums.

分子線では上準位の統計重みと$A$係数から$gf$を求める。いずれかがゼロの場合は、下準位エネルギーが非負で線強度が正なら、296 Kの線強度と分配関数から同位体存在比を除いて$gf$を復元する。存在比を二重に掛けない。EOSの平衡定数は分子の総数密度を決める。各線の強度は同位体種別の分配関数と下準位のBoltzmann因子から求め、誘導放出を補正する。分配関数表の温度範囲外では当該同位体種の線を加えない。

## Selection and consistency checks

電気双極子遷移の候補を量子数で絞り、原表ごとに遷移の強度と波長の整合性を確認する。

Kuruczの`gfall`（2017年10月8日）と`gfpred`（2018年4月26日）の双方にないイオンを対象とした。各イオンに一つの原表を割り当て、`sources.csv`の152件について束縛準位数と採用線数を検査する。上下とも電離限界未満で、電子配置から得たパリティが変わり、$|J_u-J_l|\leq1$かつ$J_u+J_l\geq1$となる遷移をE1候補とする。これらは必要条件であり、多重極の同定を保証しない。

波数$\tilde\nu$を$\mathrm{cm^{-1}}$、$A_{ul}$を$\mathrm{s^{-1}}$で表すと、比較に用いる値は

$$
(gf)_A=1.49919(2J_u+1)A_{ul}/\tilde\nu^2 .
$$

CHIANTIではNISTの電離限界を使い、観測エネルギーが$-1$なら理論値を採用する。波長ゼロの行を除き、波長の絶対値から波数を求める [Dufresne et al. (2024)](https://doi.org/10.3847/1538-4357/ad6765)。Fe XVIIIとFe XXVでは$gf>0$、$|gf-(gf)_A|\leq0.01(gf)_A$、$|\Delta E/(hc\tilde\nu)-1|\leq0.01$を追加条件とした。

APAPのADF04では原表の電離限界と準位差を用いる。双極子Born極限$B$が負の行を含む表では負の行、それ以外では正の行を選ぶ。$\tilde\nu=\Delta E/(hc)$として$gf=|B|\tilde\nu/(4R_\infty)$、$R_\infty=109737.316 {\rm cm^{-1}}$を用い、$|gf-(gf)_A|\leq0.01gf$を要求した [Mao et al. (2020)](https://doi.org/10.1051/0004-6361/202039195)、[Mao et al. (2021)](https://doi.org/10.1051/0004-6361/202141464)。

自然幅には吸収線の選別前に収録された束縛準位間の全放射分枝を用いる。$\Gamma_j=\sum_{k:E_k<E_j} A_{jk}$とすると、波数でのLorentz半値半幅は$(\Gamma_l+\Gamma_u)/(4\pi c)$となる。吸収から除いた遷移も寿命に寄与し得る。
