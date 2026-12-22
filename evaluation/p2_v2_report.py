import glob, os, sys, numpy as np, pandas as pd
R=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'); sys.path.insert(0,f'{R}/evaluation')
from stats import signflip, holm
A=pd.concat([pd.read_csv(f) for f in glob.glob(f'{R}/results/p2v2_*.csv') if 'units' not in f])
U=pd.concat([pd.read_csv(f) for f in glob.glob(f'{R}/results/p2v2_units_*.csv')])
G=A.group.nunique(); print('groups',G,'segments',U[U.scenario=='nominal'].groupby('group').seg.nunique().sum())
v=A.pivot_table(index='method',columns='scenario',values='valid',aggfunc='sum').astype(int); v['total']=v.sum(axis=1)
v=v.join(A[A.scenario=='nominal'].groupby('method')[['cov','worst','width','wink']].mean().round(1)); print(v.sort_values(['total','wink'],ascending=[False,True]).to_string())
print('\nGuard vs same-width uniform widening (nominal, per segment; group = unit for the last column)')
u=U[U.scenario=='nominal'].pivot_table(index=['group','seg'],columns='method',values='w'); w=A.pivot_table(index=['group','scenario'],columns='method',values='worst')
va=A.pivot_table(index=['group','scenario'],columns='method',values='valid',aggfunc='first').astype(int); out=[]
for b in ['iEKF','cKF','Envelope','Mondrian-SOC','Group-SCP','DEN-CP v2','ACI','AgACI','PID','EKF']:
    d=(u[f'W({b})']-u[f'G({b})']).dropna(); dg=d.groupby('group').mean()
    out.append(dict(base=b,valid_B=va[b].sum(),valid_G=va[f'G({b})'].sum(),valid_W=va[f'W({b})'].sum(),wink_gain_pct=100*d.mean()/u[f'W({b})'].mean(),p_seg=signflip(d.values),groups_better=(dg>0).sum(),p_group=signflip(dg.values),worst_G_minus_W=(w[f'G({b})']-w[f'W({b})']).mean()))
o=pd.DataFrame(out); o['p_seg_holm']=holm(o.p_seg); o['p_group_holm']=holm(o.p_group); print(o.round(4).to_string(index=False))
o.to_csv(f'{R}/results/p2v2_guard_vs_width.csv',index=False)
print('\nper group nominal'); print(A[(A.scenario=='nominal')&A.method.isin(['SCP','G(DEN-CP v2)','AgACI','G(AgACI)','G(ACI)','G(PID)'])].pivot(index='group',columns='method',values=['cov','worst','width']).round(1).to_string())
