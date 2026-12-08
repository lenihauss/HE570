# Stacked timeline per UVP6-LF deployment: wind, radiation, tide, flux anomalies, size-spectrum anomaly at 350 m
import os, glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
os.chdir(os.path.dirname(os.path.abspath(__file__)))

# --- ship underway data (DSHIP, 1 min, UTC) -> 10 min means
u = pd.read_csv('Ancillary/HE570_underway.dat', sep='\t', skiprows=[1, 2], na_values='#')
u.columns = ['time', 'chl', 'sal', 'temp', 'rad', 'wdir', 'wspd', 'tair']
u = u.set_index(pd.to_datetime(u['time'])).drop(columns='time')
# wind direction must be averaged as a vector (wind "from" direction, meteorological convention)
u['wu'] = -u.wspd * np.sin(np.deg2rad(u.wdir))
u['wv'] = -u.wspd * np.cos(np.deg2rad(u.wdir))
u = u.resample('10min').mean()

# --- sea level from Kartverket (hourly, local time UTC+1), read by column position:
# observations end at character 33, astronomical prediction at character 41.
# Masfjorden contains the prediction only, Lurefjorden both.
def sealevel(f):
    t = pd.read_fwf(f, comment='#', colspecs=[(0, 25), (25, 33), (33, 41)],
                    names=['time', 'obs', 'pred'], header=None)
    t.index = pd.to_datetime(t['time'], utc=True).dt.tz_localize(None)   # -> UTC
    t = t[['obs', 'pred']].astype(float)
    t['rate'] = (t.pred.shift(-1) - t.pred.shift(1)) / 2   # cm/h, centred difference (+ flood, - ebb)
    t = t.resample('10min').interpolate()                  # linear between hours
    return t
tide = {'M': sealevel('Ancillary/vannstandsdata_Masfjorden_60.87068_5.397.txt'),
        'L': sealevel('Ancillary/vannstandsdata_Lurefjorden_60.72493_5.04984.txt')}

# --- UVP6-LF particle data
deployments = {'20210304': 'M7-1', '20210307': 'M7-2', '20210312': 'L7-1', '20210314': 'L7-2'}
def load(f):
    p = os.path.basename(f).split('_')
    return pd.read_csv(f, sep='\t').assign(deployment=deployments[p[3]], depth=int(p[5]))
d = pd.concat([load(f) for f in glob.glob('UVP6lf/*/*.tsv')], ignore_index=True)
d['datetime'] = pd.to_datetime(d['datetime'], format='%Y%m%d%H%M%S')
# trim 30 min at start and end of each record (deployment/recovery disturbance)
g = d.groupby(['deployment', 'depth'])['datetime']
d = d[(d['datetime'] >= g.transform('min') + pd.Timedelta('30min')) &
      (d['datetime'] <= g.transform('max') - pd.Timedelta('30min'))].copy()
d['ESD_mm'] = 2 * np.sqrt(0.002342 * d['area']**1.136 / np.pi)
d = d[(d['ESD_mm'] > 0.1) & (d['ESD_mm'] < 1)]          # same size range as the flux plots
d['abund'] = d['nbr'] / (d['imgcount'] * 0.6)             # particles per L
d['flux'] = 2.8649 * (d['ESD_mm'] / 10)**2.24 * d['abund'] * 1000

bins = np.geomspace(0.1, 1, 9)                            # 8 log-spaced size classes
d['sizeclass'] = pd.cut(d['ESD_mm'], bins)

colors = {30: 'lightblue', 80: 'tab:cyan', 180: 'blue', 350: 'k'}
for dep in deployments.values():
    x = d[d.deployment == dep]
    flux = (x.groupby(['depth', 'datetime'])['flux'].sum().unstack('depth')
              .resample('10min').mean())
    # same time-of-day window for all deployments: 06:00 UTC on day 1 to 14:00 UTC on day 2
    t0 = flux.index.min().normalize() + pd.Timedelta('6h')
    t1 = t0 + pd.Timedelta('32h')
    w = u.loc[t0:t1]

    # size spectrum at 350 m: log2 of abundance relative to the deployment mean per size class
    s = (x[x.depth == 350].groupby(['datetime', 'sizeclass'], observed=False)['abund'].sum()
           .unstack().resample('10min').mean())
    s_anom = np.log2(s / s.mean()).replace(-np.inf, np.nan)

    fig, ax = plt.subplots(5, 1, figsize=(13, 12), sharex=True,
                           gridspec_kw={'height_ratios': [1, 1, 1, 2, 1.5]})
    # night shading in every panel (global radiation < 5 W/m2)
    night = w.rad < 5
    for a in ax:
        a.fill_between(w.index, 0, 1, where=night, color='grey', alpha=0.15,
                       transform=a.get_xaxis_transform(), lw=0)

    ax[0].plot(w.index, w.wspd, 'k')
    ax[0].set_ylabel('Wind (m s$^{-1}$)')
    q = w.iloc[::6]                                       # one arrow per hour, pointing downwind
    ax[0].quiver(q.index, np.full(len(q), w.wspd.max() * 1.15), q.wu, q.wv,
                 scale=150, width=0.0015)
    ax[0].set_ylim(0, w.wspd.max() * 1.35)

    ax[1].plot(w.index, w.rad, 'orange')
    ax[1].set_ylabel('Radiation (W m$^{-2}$)')

    tl = tide[dep[0]].loc[t0:t1]
    ax[2].plot(tl.index, tl.pred, 'tab:blue', label='predicted')
    if tl.obs.notna().any():
        ax[2].plot(tl.index, tl.obs, 'tab:blue', ls=':', label='observed')
    ax[2].set_ylabel('Sea level (cm)', color='tab:blue'); ax[2].legend(fontsize=8, loc='upper left')
    a2 = ax[2].twinx()
    a2.plot(tl.index, tl.rate, 'tab:purple', lw=0.8)
    a2.axhline(0, color='tab:purple', lw=0.5, ls='--')
    a2.set_ylabel('d(level)/dt (cm h$^{-1}$)', color='tab:purple')

    for depth in flux.columns:                            # flux as % deviation from deployment mean
        ax[3].plot(flux.index, 100 * (flux[depth] / flux[depth].mean() - 1),
                   color=colors[depth], label=f'{depth} m (mean {flux[depth].mean():.0f})')
    ax[3].axhline(0, color='grey', lw=0.5); ax[3].set_ylim(-50, 75)   # same scale for all deployments
    ax[3].set_ylabel('Flux anomaly (%)'); ax[3].legend(ncol=4, fontsize=8, loc='upper left')

    im = ax[4].pcolormesh(s_anom.index, np.sqrt(bins[:-1] * bins[1:]), s_anom.T.values,
                          cmap='RdBu_r', vmin=-1.5, vmax=1.5, shading='nearest')  # y = class centres
    ax[4].set_yscale('log'); ax[4].set_ylabel('ESD (mm), 350 m')
    fig.colorbar(im, ax=ax[4], orientation='horizontal', fraction=0.08, pad=0.25,
                 label='log$_2$ abundance relative to deployment mean')

    ax[0].set_xlim(t0, t1)
    ax[-1].xaxis.set_major_locator(mdates.HourLocator(byhour=range(0, 24, 3)))
    ax[-1].xaxis.set_major_formatter(mdates.DateFormatter('%d.%m. %H:%M'))
    ax[0].set_title(f'{dep}  (UTC; grey = night)', loc='left')
    plt.savefig(f'plots/10_UVP6lf_drivers_{dep}.png', dpi=130, bbox_inches='tight')
    plt.close()
    print('saved', dep)
