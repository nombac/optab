# 純水素の電離と断熱圧縮

[Optab II 技術資料](README.md) · 論文付録A · 計算版 `b7917ee`

## An example with partially ionised hydrogen

純水素のSaha平衡を例に、電離に費やされるエネルギーが比熱を増やし、断熱圧縮時の温度上昇を抑える仕組みを示す。

水素の電離のみを許し、分子、励起状態、電子質量の質量密度への寄与を省いた例を考える。水素核数密度を$N=\rho/m_{\rm H}$、電離度を$\alpha$とすると、$n_p=n_e=\alpha N$、$n_{\rm HI}=(1-\alpha)N$である。数密度で定義したSaha平衡定数を$K_n$、電離エネルギーを$I$と書くと、

$$
\frac{\alpha^2}{1-\alpha}N=K_n(T),\qquad
 K_n(T)\propto T^{3/2}\exp[-I/(k_{\rm B}T)],\qquad
 L\equiv\frac{d\ln K_n}{d\ln T}=\frac32+\frac{I}{k_{\rm B}T}.
$$

対数微分すると$[2/\alpha+1/(1-\alpha)]\,d\alpha+d\ln\rho=L\,d\ln T$となる。$F=\alpha(1-\alpha)/(2-\alpha)$と置けば、既知の平衡解$\alpha$から

$$
\left(\frac{\partial\alpha}{\partial\ln T}\right)_\rho=FL,\qquad
 \left(\frac{\partial\alpha}{\partial\ln\rho}\right)_T=-F
$$

が直ちに決まる。$P=(1+\alpha)Nk_{\rm B}T$と
$u=[3(1+\alpha)k_{\rm B}T/2+\alpha I]/m_{\rm H}$を微分して、

$$
\chi_T=1+\frac{FL}{1+\alpha},\qquad
 \chi_\rho=1-\frac{F}{1+\alpha},\qquad
 c_V=\frac{k_{\rm B}}{m_{\rm H}}\left[\frac32(1+\alpha)+FL^2\right].
$$

等温で圧縮すると再結合により圧力の上昇が緩和される。定積で加熱すると電離と電子の並進運動にもエネルギーが使われ、比熱には$FL^2$の項が加わる。$\Gamma_1=\chi_\rho+P\chi_T^2/(\rho T c_V)$に代入し、$f=F/(1+\alpha)$とすると

$$
\Gamma_1=\frac53-\frac{2f(L-3/2)^2}{3(3/2+fL^2)} .
$$

部分電離域での低下と、中性または完全電離の極限での$5/3$への回復を同じ式で説明できる。この例は微分法の説明に限り、標準計算では励起状態と他の化学種も含める。
