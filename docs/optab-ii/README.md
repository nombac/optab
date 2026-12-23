# Optab II 技術資料

Optab II の計算手順と検証結果を、検証した物理量ごとにまとめた。計算の基準は [`b7917ee`](https://github.com/nombac/optab/tree/b7917ee3f46d591ac8b507ed147073ac6be1766a) であり、この文書を置いたブランチのコードとは異なる。表は論文の集計結果で、今回の文書化に伴う再計算は行っていない。

## 読み方

- 計算条件と試験ごとの母集団は[比較条件](reproducibility.md#tests)、数値差の分布は[誤差統計](reproducibility.md#results)を参照。
- 水素の準位を変えるときは平衡を解き直す。高電離イオンの線や水蒸気の線を切り替える試験では、平衡組成を固定する。
- 高温の227点は11準位モデルで注意基準を下回る状態。両準位モデルで基準を下回る118点と、11準位でのみ下回る109点の結果も区別した。注意基準は精度保証を与えない。

## 論文との対応

| 技術文書 | 対応箇所 |
| --- | --- |
| [純水素の電離と断熱圧縮](thermodynamic-derivatives.md) | 付録A |
| [水素分子・分子イオンの回転振動準位と平衡定数](hydrogen-partition-functions.md) | 付録B |
| [中性水素の準位選択と定圧・定密度試験](hydrogen-cutoff-sensitivity.md) | 付録B、本文4.1–4.2 |
| [光電離データと準位人口の規格化](atomic-populations.md) | 付録B |
| [線表の選択、遷移確率と自然幅の検査](line-data-validation.md) | 付録B |
| [高電離イオン152種の追加と規格化試験](supplementary-ion-lines.md) | 付録B、D、本文4.3 |
| [鉄・ニッケルの候補線と水蒸気の吸収](opacity-discrepancies.md) | 付録B、本文4.3 |
| [計算条件、比較格子と誤差統計](reproducibility.md) | 付録C |
| [差分検証、波数分解能と分子平衡の境界](numerical-convergence.md) | 付録C、本文3.3 |
| [非理想性の診断と閾値への感度](nonideal-diagnostics.md) | 付録D |

## 診断図（PDF）

- [水素の電離と熱力学応答](figures/hydrogen.pdf)
- [束縛エネルギー下限と平均不透明度](figures/cutoffs.pdf)
- [Fe・Ni の候補線](figures/iron.pdf)
- [水蒸気の線と Rosseland 平均](figures/water.pdf)

比較専用の入力など、再計算に必要な資料の範囲は[再現手順](reproducibility.md)に記す。原子・分子データベースの原表は配布していない。
