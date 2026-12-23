# 鉄・ニッケルの候補線と水蒸気の吸収

[Optab II 技術資料](README.md) · 論文付録B、本文4.3 · 計算版 `b7917ee`

## Missing iron and nickel transitions

鉄とニッケルの未収録線を補うとPlanck平均はOPCDに近づくが、Rosseland平均には系統的な不足が残る。

$\log T=5.30$--$5.50$の62点でOP4STARS 1.3の元素別単色断面積からGS98混合気体の$\kappa_{\mathrm{R}}$を復元した [Seaton (2005)](https://doi.org/10.1111/j.1745-3933.2005.00019.x)、[Badnell et al. (2005)](https://doi.org/10.1111/j.1365-2966.2005.08991.x)。OPCD表値との相対差は全点で0.066\%未満であった。

各モデルの組成を固定し、全成分での$\kappa_{\mathrm{R}}$を$K$、FeまたはNiを除いた値を$K_{-\mathrm{Fe}},K_{-\mathrm{Ni}}$、両方を除いた値を$K_0$とする。除去順による差を平均し、Feの寄与を

$$
C_{\rm Fe}=\tfrac12[(K-K_{-\rm Fe})+(K_{-\rm Ni}-K_0)]
$$

と定めた。Niも同様で、残りは$K_0$である。各寄与のOPとOptabの差を各点のOPCD表値で割って合計し、3成分の合計で規格化するとFeは62.96\%、Niは27.87\%となる。電子散乱を固定してもそれぞれ63.00\%、27.88\%である。調和平均の分解は一意ではなく、OPの元素別合計から個々の吸収過程は分離できない。

### iron-figure

[Fe・Niの候補線の有無（PDF）](figures/iron.pdf)

上段は Rosseland 平均、下段は Planck 平均の対 OPCD 比。右列で Fe XI–XIII と Ni XI–XII の線を追加した。各曲線は同一温度の点を結び、破線は比が1となる位置を示す。

### iron

Line additions at fixed composition for 62 states. For each mean, $r$ is the Optab to OPCD ratio and $D$ is the mean of $100|r-1|$. $F$ measures the fraction of the summed Rosseland deficit recovered.

| Added lines | Rosseland median $r$ | Rosseland $D$ (%) | $F$ (%) | Planck median $r$ | Planck $D$ (%) |
| --- | --- | --- | --- | --- | --- |
| None | 0.554 | 42.22 | 0.0 | 0.854 | 27.60 |
| Fe XI--XIII | 0.643 | 33.45 | 20.8 | 0.937 | 8.49 |
| Ni XI--XII | 0.569 | 40.46 | 4.2 | 0.855 | 26.75 |
| Both sets (five ions) | 0.671 | 31.05 | 26.5 | 0.942 | 7.82 |
| Five ions + Ni XIII--XVI | 0.671 | 29.12 | 31.0 | 0.995 | 5.79 |
| Nine ions + bound PLUS lines | 0.736 | 24.44 | 42.1 | 1.001 | 4.96 |

候補線にはFe XI--XIIIのAPAPとNi XI--XVIのCHIANTIを用いた [Dufresne et al. (2024)](https://doi.org/10.3847/1538-4357/ad6765)。FeにはADF04の推奨エネルギーを用い、Fe XIで準位差がゼロの1本と$gf$と$A$が整合しない2本を吸収から除いた。Ni XIは全599準位に理論エネルギーを用い、電気双極子遷移の$A$を原表の$gf$と準位差から再計算した。Ni XIIにはFe XVIIIと同じ整合性条件を課した。

図 [Fe と Ni](opacity-discrepancies.md#iron-figure)と表 [Fe と Ni](opacity-discrepancies.md#iron)では標準の152イオンを維持し、$\kappa_{\mathrm{R}}$には候補線の単色吸収を加えて再積分し、$\kappa_{\mathrm{P}}$には各線の積分強度を線中心のPlanck関数で重み付けして加えた。各点の$\kappa_{\mathrm{R}}$の対OPCD比を追加前に$r_0$、追加後に$r$とすると、不足の解消率は

$$
F=100\,\frac{\sum_i(r_i-r_{0,i})}{\sum_i(1-r_{0,i})}
$$

であり、中央値の差からは求めない。FeとNiのVII--XIXの既存線だけをOPのイオン分率で再重み付けする別試験では平衡組成全体を置き換えていない。

さらにOpacity ProjectのSUPERSTRUCTUREによる補足線表PLUS（CDS VI/89A、注6、`plus.13`--`plus.15`）からFe XI--XIIIの遷移を選び、上準位がAPAPの最高準位より高く電離限界未満のものを加えた。重複の除去はエネルギーに基づく近似で、APAPの分配関数を固定した。電離限界以上も含めると$F=44.6\%$となるが、自動電離幅と光電離との重複に不確実性がある。これらの試験線は標準表に含めない。

各単色格子で規格化したRosseland重みを用い、帯域ごとの逆不透明度積分の差（OptabからOPを引いた値）に各点のOPCDの$\kappa_{\mathrm{R}}$を掛け、62点で合計した。全帯域の差の72.5\%が70--200 eVにあり、90--120 eVだけで24.5\%を占める。5イオンの追加で90--120 eVの差は約28\%縮小した。この帯域別統計は$F$とは異なり、単色格子の違いにも依存する。標準線表での帯域別の分解能試験を[分解能試験](numerical-convergence.md)に示す。

OPの元素別Planck平均を同じ組成で混合すると、OPCDの$\kappa_{\mathrm{P}}$を全62点で相対差0.043\%未満で再現できた。標準の$\kappa_{\mathrm{P}}$が過小な52点について、各元素の差（OPからOptabを引いた値）を各点のOPCD表値で割って合計し、$\sum_i(1-r_{0,i})$で規格化した。ここで$r_{0,i}$は標準の$\kappa_{\mathrm{P}}$の対OPCD比である。Feは83.49\%、Niは18.15\%を占めた。他元素には逆符号の寄与もある。OPの元素別合計から線と連続吸収は分離できない。

同じ52点で、5イオンの線による$\kappa_{\mathrm{P}}$の増分を各点のOPCD表値で割って合計すると、不足の77.82\%に相当した。この増分の86.25\%は30--70 eVにある。上記の$\kappa_{\mathrm{R}}$の帯域別診断とは対象点と積分量が異なる。5イオンの追加で52点中51点がOPCDに近づいた。残る1点は過小から過大に転じて差が拡大し、当初から過大な10点でも差が拡大した。

62点で$\kappa_{\mathrm{P}}$の相対不足$1-\kappa_{\mathrm{P}}^{\rm Optab}/\kappa_{\mathrm{P}}^{\rm OPCD}$が最大の点（$\log T=5.30$、OPCDの$\log n_e=15.5$）で、Fe全体に占めるFe XIIの割合はFastChemで57.82\%、OPで58.06\%であった。標準の$\kappa_{\mathrm{P}}$は$10.05 {\rm cm^2\,g^{-1}}$、OPCDは$42.96 {\rm cm^2\,g^{-1}}$である。Fe XIIの線だけで不足の54.86\%、5イオンで92.92\%を補い、5イオン追加後の対OPCD比は0.946となった。

## Molecular line absorption at low temperatures

$3162$ Kの代表点では、水の吸収線が近赤外域で光の通りやすい波長域を狭め、Rosseland平均を押し上げる。

$\log T=3.50$の20点と、OPCDの$\log n_e=11.5$で$\log T=3.55$--$3.75$の5点について、平衡組成と線の選別を固定した。各成分を単色消散から除いて$\kappa_{\mathrm{R}}$を再積分した。OPの元素別断面積から復元した$\kappa_{\mathrm{R}}$とOPCDの表値の相対差は25点で最大0.062\%未満であった。

### water

[水蒸気（PDF）](figures/water.pdf)

Effect of water lines at 3162 K. (a) Rosseland means relative to OPCD with all sources, without water lines and without molecular lines. The dotted line marks the density used in (b). (b) Cumulative integral of the normalised Rosseland weight divided by the monochromatic mass extinction, starting at short wavelengths. Shading indicates 1.6--2.5 $\mu$m.

図 [水蒸気](opacity-discrepancies.md#water)の縦の点線に対応する状態（3162 K、密度 $1.73\times10^{-7}$ g cm$^{-3}$）で、全過程を含む$\kappa_{\mathrm{R}}$は0.02863、OPCDは0.01009 $\mathrm{cm^2\,g^{-1}}$である。主同位体種$\mathrm{H}_2{}^{16}\mathrm{O}$の線だけを除くと対OPCD比は0.804で、水の全7同位体種を除いた0.802に近い。分子線を全て除くと0.715、分子線のうち水だけを残すと2.774となった。OH、CO、原子・イオンの線をそれぞれ単独で除くと2.802、2.810、2.710であった。調和平均なのでこれらの効果は加算できない。

1.6--2.5 $\mu{\rm m}$では、帯域内で重みを規格化した調和平均がOPで0.00218、Optabで0.02033、水の線を除くと0.00186 $\mathrm{cm^2\,g^{-1}}$となる。水の線は連続吸収の弱い波長域の消散を増し、逆不透明度の積分を小さくする。この帯域が積分差に占める割合87.7\%は、各モデルの全域で規格化した重みを用い、この帯域での積分差を全域の積分差で割った値である。
