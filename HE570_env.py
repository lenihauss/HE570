import pandas as pd
import matplotlib.pyplot as plt
import os


######load CTD data (downloaded from Pangaea 19/20/2020

script_path = os.path.abspath('__file__') # i.e. /path/to/dir/script.py
script_dir = os.path.split(script_path)[0] #i.e. /path/to/dir/
rel_path = "HE570-CTD.tab" # relative path to data file
abs_file_path = os.path.join(script_dir, rel_path)
df = pd.read_csv(abs_file_path,"\t", skiprows=69)


ctd.rename(columns={'Depth water [m]': 'depth', 'Press [dbar]': 'pressure', 'Temp [°C]': 'temp','Sal': 'salinity','O2 [µmol/l]': 'ox','Fluorometer [arbitrary units]': 'chl_raw',}, inplace=True)
print(ctd)
print(ctd.columns)
##SELECT LUREJORD CENTRAL STATION ONLY
lctd= ctd.query('60.69 <= Latitude <= 60.698 & 5.14 <= Longitude <= 5.16')
lctd = lctd.groupby(['depth'], as_index=False).agg(
                      {'temp':['mean','std'],'salinity':['mean','std'], 'ox':['mean','std'], 'chl_raw':['mean','std']})
lctd.columns = ['depth','temp','sd_temp','salinity','sd_salinity', 'ox', 'sd_ox', 'chl', 'sd_chl']
lctd.reindex(columns=sorted(lctd.columns))
print(lctd)
##SELECT MASFORD
mctd= ctd.query('60.87 <= Latitude <= 60.875 & 5.41 <= Longitude <= 5.42')
mctd = mctd.groupby(['depth'], as_index=False).agg(
                      {'temp':['mean','std'],'salinity':['mean','std'], 'ox':['mean','std'], 'chl_raw':['mean','std']})
mctd.columns = ['depth','temp','sd_temp','salinity','sd_salinity', 'ox', 'sd_ox', 'chl', 'sd_chl']
mctd.reindex(columns=sorted(mctd.columns))
print(mctd)

fig = plt.figure(1, figsize=(10, 6))

#######TEMPERATURE, SALINITY, OXYGEN AND CHL-a FOR LUREFJORDEN
ax1 = fig.add_subplot(1,2,2)
plt.title("B", x=0.05, y=0.92, color="black", fontweight='bold', fontsize = 14)
ax1.set_ylim(480, 0)
ax1.set_xlim(0, 11)
ax2 = ax1.twiny()
ax3 = ax1.twiny()
ax4 = ax3.twiny()
ax3.set_ylim(480,0)
ax3.set_xlim(0, 1.5)
ax2.set_ylim(480, 0)
ax2.set_xlim(0, 300)
ax4.set_ylim(480, 0)
ax4.set_xlim(30, 36)
ax4.fill_betweenx(lctd.depth, lctd.salinity-lctd.sd_salinity, lctd.salinity+lctd.sd_salinity, facecolor='grey', alpha=0.3)
ax4.plot(lctd.salinity, lctd.depth, c='black', label = 'Salinity')
ax4.spines['top'].set_position(('outward', 40)) # set the position of the second x-axis to bottom
ax4.xaxis.set_ticks_position('top') # set the position of the second x-axis to bottom
ax4.xaxis.set_label_position('top') # set the position of the second x-axis to bottom
ax4.spines['bottom'].set_position(('outward', 40))
ax4.set_xlabel('Salinity (PSU)        ',fontsize=12)
ax1.fill_betweenx(lctd.depth, lctd.temp-lctd.sd_temp, lctd.temp+lctd.sd_temp, facecolor='red', alpha=0.3)
ax1.plot(lctd.temp, lctd.depth, c='red', label = 'Temperature')
ax1.set_xlabel('Temperature (°C)',fontsize=12)
ax1.set_ylabel('Depth (m)',fontsize=12)
ax2.fill_betweenx(lctd.depth, lctd.ox-lctd.sd_ox, lctd.ox+lctd.sd_ox, facecolor='blue', alpha=0.3)
ax2.plot(lctd.ox, lctd.depth, c='blue', label = 'Oxygen      ')
ax2.set_xlabel('Oxygen ($µmol\ L^{-1}$)',fontsize=12)
ax3.fill_betweenx(lctd.depth, lctd.chl-lctd.sd_chl, lctd.chl+lctd.sd_chl, facecolor='green', alpha=0.3)
ax3.plot(lctd.chl, lctd.depth, c='green', label = 'Chl-$a$')
ax3.xaxis.set_ticks_position('bottom') # set the position of the second x-axis to bottom
ax3.xaxis.set_label_position('bottom') # set the position of the second x-axis to bottom
ax3.spines['bottom'].set_position(('outward', 40))
ax3.set_xlabel('Chlorophyll-$a$ ($mg\ m^{-3}$)',fontsize=12)
ax1.spines['right'].set_visible(False)
ax2.spines['right'].set_visible(False)
ax3.spines['right'].set_visible(False)
ax4.spines['right'].set_visible(False)
#plt.legend(loc="lower right")
ax1.legend(bbox_to_anchor=(0.665, 0.3), frameon=False)
ax2.legend(bbox_to_anchor=(0.65, 0.2),  frameon=False)
ax3.legend(bbox_to_anchor=(0.9, 0.1), frameon=False)
ax4.legend(bbox_to_anchor=(0.65, 0.4), frameon=False)

#######TEMPERATURE, SALINITY, OXYGEN AND CHL-a FOR MASFJORDEN
ax5 = fig.add_subplot(1,2,1)
plt.title("A", x=0.05, y=0.92, color="black", fontweight='bold', fontsize = 14)
ax5.set_ylim(480, 0)
ax5.set_xlim(0, 11)
ax6 = ax5.twiny()
ax7 = ax5.twiny()
ax8 = ax7.twiny()
ax7.set_ylim(480,0)
ax7.set_xlim(0, 1.5)
ax6.set_ylim(480, 0)
ax6.set_xlim(0, 300)
ax8.set_ylim(480, 0)
ax8.set_xlim(30, 36)
ax8.fill_betweenx(mctd.depth, mctd.salinity-mctd.sd_salinity, mctd.salinity+mctd.sd_salinity, facecolor='grey', alpha=0.3)
ax8.plot(mctd.salinity, mctd.depth, c='black', label = 'Salinity')
ax8.spines['top'].set_position(('outward', 40)) # set the position of the second x-axis to bottom
ax8.xaxis.set_ticks_position('top') # set the position of the second x-axis to bottom
ax8.xaxis.set_label_position('top') # set the position of the second x-axis to bottom
ax8.spines['bottom'].set_position(('outward', 40))
ax8.set_xlabel('Salinity (PSU)        ',fontsize=12)
ax5.fill_betweenx(mctd.depth, mctd.temp-mctd.sd_temp, mctd.temp+mctd.sd_temp, facecolor='red', alpha=0.3)
ax5.plot(mctd.temp, mctd.depth, c='red', label = 'Temperature')
ax5.set_xlabel('Temperature (°C)',fontsize=12)
ax5.set_ylabel('Depth (m)',fontsize=12)
ax6.fill_betweenx(mctd.depth, mctd.ox-mctd.sd_ox, mctd.ox+mctd.sd_ox, facecolor='blue', alpha=0.3)
ax6.plot(mctd.ox, mctd.depth, c='blue', label = 'Oxygen      ')
ax6.set_xlabel('Oxygen ($µmol\ L^{-1}$)',fontsize=12)
ax7.fill_betweenx(mctd.depth, mctd.chl-mctd.sd_chl, mctd.chl+mctd.sd_chl, facecolor='green', alpha=0.3)
ax7.plot(mctd.chl, mctd.depth, c='green', label = 'Chl-$a$')
ax7.xaxis.set_ticks_position('bottom') # set the position of the second x-axis to bottom
ax7.xaxis.set_label_position('bottom') # set the position of the second x-axis to bottom
ax7.spines['bottom'].set_position(('outward', 40))
ax7.set_xlabel('Chlorophyll-$a$ ($mg\ m^{-3}$)',fontsize=12)
ax5.spines['right'].set_visible(False)
ax6.spines['right'].set_visible(False)
ax7.spines['right'].set_visible(False)
ax8.spines['right'].set_visible(False)

###show and save

plt.tight_layout()
os.chdir('V://Daten/Students/KeaWitting')
plt.savefig('HE570_centralstations_meanCTD.pdf')
plt.show()

