# Fluctuations in UVP6-LF flux on the drifting trap lines:
# (1) which size classes drive them, (2) do 80 m and 350 m co-vary, and with which lag?
import os, glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
os.chdir(os.path.dirname(os.path.abspath(__file__)))

# Deployments, identified by the date in the file name (files are duplicated across folders)
deployments = {'20210304': 'M7-1', '20210307': 'M7-2', '20210312': 'L7-1', '20210314': 'L7-2'}
files = {os.path.basename(f): f for f in glob.glob('UVP6lf/*/*.tsv')}  # unique by file name

def load(f):
    parts = os.path.basename(f).split('_')
    return pd.read_csv(f, sep='\t').assign(deployment=deployments[parts[3]], depth=int(parts[5]))

d = pd.concat([load(f) for f in files.values()], ignore_index=True)
d['datetime'] = pd.to_datetime(d['datetime'], format='%Y%m%d%H%M%S')

# Size and flux per size class, as in 5_HE570_UVP6lf_timeseries.py (Kiko et al. 2017)
d['ESD_mm'] = 2 * np.sqrt(0.002342 * d['area']**1.136 / np.pi)
d = d[d['ESD_mm'] > 0.1]
d['flux'] = 2.8649 * (d['ESD_mm'] / 10)**2.24 * d['nbr'] / (d['imgcount'] * 0.6) * 1000
d['size'] = pd.cut(d['ESD_mm'], [0.1, 0.5, 1, np.inf], labels=['0.1-0.5 mm', '0.5-1 mm', '>1 mm'])

# Flux per deployment, depth, time step and size group, averaged to 10 min
f = (d.groupby(['deployment', 'depth', 'datetime', 'size'], observed=True)['flux'].sum()
       .unstack('size', fill_value=0)
       .groupby(['deployment', 'depth']).resample('10min', level='datetime').mean())
f['0.1-1 mm'] = f['0.1-0.5 mm'] + f['0.5-1 mm']

def xcorr(a, b, maxlag=36):
    """Correlation of a(t) with b(t+lag); lag in 10-min steps. Positive lag: b follows a."""
    a, b = a.align(b, join='inner')
    a, b = (a - a.mean()) / a.std(), (b - b.mean()) / b.std()
    lags = np.arange(-maxlag, maxlag + 1)
    return lags / 6, [a.corr(b.shift(-l)) for l in lags]   # lags in hours

fig, ax = plt.subplots(4, 2, figsize=(14, 13), gridspec_kw={'width_ratios': [3, 1]})
for i, dep in enumerate(deployments.values()):
    for depth, col in [(80, 'tab:cyan'), (350, 'k')]:
        s = f.loc[(dep, depth)]
        ax[i, 0].plot(s.index, s['0.1-0.5 mm'], color=col, label=f'{depth} m, 0.1-0.5 mm')
        ax[i, 0].plot(s.index, s['0.5-1 mm'], color=col, ls='--', label=f'{depth} m, 0.5-1 mm')
        # share of the variability (variance of 0.1-1 mm flux) carried by the small particles
        c = s[['0.1-0.5 mm', '0.5-1 mm']]
        share = (c.var()['0.1-0.5 mm'] + c.cov().iloc[0, 1]) / c.sum(axis=1).var()
        print(f'{dep} {depth:>3} m: mean flux 0.1-1 mm = {s["0.1-1 mm"].mean():6.1f}, '
              f'>1 mm = {s[">1 mm"].mean():5.1f}; small/large r = {c.corr().iloc[0,1]:.2f}; '
              f'variance share 0.1-0.5 mm = {share:.2f}')
    lag, r = xcorr(f.loc[(dep, 80), '0.1-1 mm'], f.loc[(dep, 350), '0.1-1 mm'])
    ax[i, 1].plot(lag, r, 'k'); ax[i, 1].axvline(0, color='grey', lw=0.5)
    print(f'{dep}: max r(80 m, 350 m) = {max(r):.2f} at lag {lag[np.nanargmax(r)]:+.1f} h')
    ax[i, 0].set_title(dep, loc='left'); ax[i, 0].set_ylabel('Flux (mg C m$^{-2}$ d$^{-1}$)')
    ax[i, 1].set_ylabel('r (80 m vs 350 m)')
ax[0, 0].legend(ncol=2, fontsize=8); ax[3, 1].set_xlabel('Lag of 350 m behind 80 m (h)')
plt.tight_layout()
plt.savefig('plots/9_UVP6lf_fluctuations.png', dpi=150)
