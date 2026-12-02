from pathlib import Path
import json,os
p=Path(__file__).resolve().parent
os.environ['MPLCONFIGDIR']=str(p/'mpl_cache')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
r=json.loads((p/'comparison.json').read_text())['rows']
fig,ax=plt.subplots(figsize=(7,4.5),layout='constrained')
for t in sorted({v['T_K'] for v in r}):
 rows=[v for v in r if v['T_K']==t]
 assert len(rows)==21
 shown=rows[::2]
 ax.semilogx([v['P_bar'] for v in shown],[v['ratio'] for v in shown],'o-',label=f'{t:,.0f} K',linewidth=1.8,markersize=4)
ax.axhline(1,color='gray',linestyle=':',linewidth=1)
ax.set(xlabel='Pressure (bar)',ylabel='Corrected / original Planck mean',title='Effect of the optab level-import fix\nSame EOS populations; molecular lines excluded',xlim=(1e-10,1e3))
ax.legend();ax.grid(alpha=.25)
fig.savefig(p/'plot_level_import_fix.png',dpi=180)
fig.savefig(p/'plot_level_import_fix.pdf')
