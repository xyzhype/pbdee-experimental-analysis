import re
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm

# Reproduce the primary PBDee peak-transmission result directly from the raw logs.
ON_FILE = Path('PBDee_DRIBBLE_TRANSMISSION_V2_ON_raw.txt')
OFF_FILE = Path('PBDee_DRIBBLE_TRANSMISSION_V2_OFF_raw.txt')

COLS = ['time_ms','upper_x','upper_y','upper_z','lower_x','lower_y','lower_z']

def parse(path, expected):
    text = path.read_text(errors='ignore')
    pat = re.compile(
        r"Condition:\s*(PBDEE_(?:ON|OFF)).*?"
        r"Trial Number:\s*(\d+).*?"
        r"Trial Signature:\s*([^\r\n]+).*?"
        r"Trigger Index:\s*(\d+).*?"
        r"Fresh Samples:\s*(\d+).*?"
        r"Sensor Sample Rate Hz:\s*([0-9.]+).*?"
        r"I2C Read Errors:\s*(\d+).*?"
        r"BEGIN_WAVEFORM\s*\n"
        r"time_ms,upper_x,upper_y,upper_z,lower_x,lower_y,lower_z\s*\n"
        r"(.*?)\nEND_WAVEFORM", re.S)
    out = []
    for m in pat.finditer(text):
        if m.group(1) != expected:
            continue
        rows=[]
        for line in m.group(8).splitlines():
            vals=line.strip().split(',')
            if len(vals)==7:
                rows.append([float(v) for v in vals])
        out.append({
            'condition':m.group(1), 'trial':int(m.group(2)),
            'trigger':int(m.group(4)), 'fresh':int(m.group(5)),
            'fs':float(m.group(6)), 'errors':int(m.group(7)),
            'df':pd.DataFrame(rows, columns=COLS)
        })
    return out

def metrics(trials):
    rec=[]
    for tr in trials:
        df=tr['df']; t=df.time_ms.to_numpy(float)
        def corrected(prefix):
            A=df[[f'{prefix}_x',f'{prefix}_y',f'{prefix}_z']].to_numpy(float)
            baseline=np.median(A[t <= -5.0], axis=0)
            return A-baseline
        U=corrected('upper'); L=corrected('lower')
        # Peak window chosen a priori for the final transmission analysis.
        m=(t >= -2.5) & (t <= 20.0)
        u_mag=np.sqrt(np.sum(U[m]**2,axis=1))
        l_mag=np.sqrt(np.sum(L[m]**2,axis=1))
        up=u_mag.max(); lp=l_mag.max()
        rec.append({'Condition':tr['condition'],'Trial':tr['trial'],
                    'Upper peak':up,'Lower peak':lp,
                    'Peak transmission':lp/up})
    return pd.DataFrame(rec)

on=parse(ON_FILE,'PBDEE_ON'); off=parse(OFF_FILE,'PBDEE_OFF')
assert len(on)==100 and len(off)==100
assert all(t['trigger']==15 for t in on+off)
assert all(t['fresh']==160 for t in on+off)
assert sum(t['errors'] for t in on+off)==0

D=metrics(on+off)
D.to_csv('PBDee_peak_trial_metrics_reproduced.csv', index=False)

# Primary model: log(lower peak) = b0 + b1*log(upper peak) + b2*PBDee_ON + error
Y=np.log(D['Lower peak'].to_numpy())
X_upper=np.log(D['Upper peak'].to_numpy())
ON=(D['Condition']=='PBDEE_ON').astype(int).to_numpy()
X=sm.add_constant(np.column_stack([X_upper,ON]))
fit=sm.OLS(Y,X).fit(cov_type='HC3')

b2=fit.params[2]
ci=fit.conf_int()[2]
effect=100*(np.exp(b2)-1)
ci_pct=100*(np.exp(ci)-1)

print(D.groupby('Condition')[['Upper peak','Lower peak','Peak transmission']].agg(['mean','std','median']))
print('\nRegression coefficients [const, log(upper), PBDee_ON]:',fit.params)
print('HC3 robust SE:',fit.bse)
print('R-squared:',fit.rsquared)
print(f'Adjusted PBDee ON effect: {effect:.3f}%')
print(f'95% CI: {ci_pct[0]:.3f}% to {ci_pct[1]:.3f}%')
print(f'p-value: {fit.pvalues[2]:.6f}')
