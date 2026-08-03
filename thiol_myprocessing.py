import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

from scipy.optimize import curve_fit

from scipy.interpolate import CubicSpline
from scipy.signal import find_peaks
from scipy.integrate import quad

from pdf_rmc_aug2023_colors_names import *


### here, doing my PDF processing with my script

## --- with solid-angle corrections, no bkgd subtracted
filename = r"/Users/anwesha/Documents/Robinson Lab/PDF/tiff_base/A_1_CdS_MSC_324_20230616-160807_496bc7_primary-dk_sub_image-0.chi"
data = pd.read_csv(filename, sep=r"\s+", header=None, skiprows=4)
#data = pd.read_csv(filename, sep="  ", header=None, skiprows=4)
dataarr = data.to_numpy()
Q_import = dataarr[:,0]
I_import = dataarr[:,1]

# Going to do some bkgd subtraction here
kapt_file = r"/Users/anwesha/Documents/Robinson Lab/PDF/tiff_base/A_empty_kapton_capillary_20230616-121155_fc6f8e_primary-dk_sub_image-0.chi"
kapt_dat = pd.read_csv(kapt_file, sep=r"\s+", header=None, skiprows=4)
kapt_arr = kapt_dat.to_numpy()
Q_kapt = kapt_arr[:,0]
I_kapt = kapt_arr[:,1]

# truncating I(q) to the usable q range [~0.6 - 26 invA from June 2023 BNL run]
C = 0.33
n1=1
n2=26
# plt.scatter(Q_kapt, C*I_kapt, label='blank kapton capillary, rescaled', s=2)
# plt.scatter(Q_import, I_import, label='sample', s=2)
# plt.scatter(Q_import, I_import - C*I_kapt, label='sample minus kapton', s=2)
# plt.xlim(n1,n2)
# plt.ylim(0, 17500)
# plt.xlabel(r'$q$ $(\AA ^{-1})$')
# plt.ylabel(r'$I(q)$')
# plt.legend(loc='upper right')
# plt.title('Background Subtraction')
# plt.show()
I_new = I_import - C*I_kapt
I_trunc = I_new[Q_import > n1]
Q_trunc = Q_import[Q_import > n1]
I_trunc = I_trunc[Q_trunc < n2]
Q_trunc = Q_trunc[Q_trunc < n2]
Form_Factor = correctness()
Q_arr = np.linspace(min(Q_trunc),max(Q_trunc),1501)
I_arr = np.interp(Q_arr,Q_trunc,I_trunc)
I_arr324 = I_arr 


filename = r"/Users/anwesha/Documents/Robinson Lab/PDF/tiff_base/A_3_CdS_MSC_350_dodecanethiol_20230616-162420_45cbd2_primary-dk_sub_image-0.chi"
data = pd.read_csv(filename, sep=r"\s+", header=None, skiprows=4)
dataarr = data.to_numpy()
Q_import = dataarr[:,0]
I_import = dataarr[:,1]
# truncating I(q) to the usable q range [~0.6 - 26 invA from June 2023 BNL run]
C = 0.33
n1=1
n2=26
# plt.scatter(Q_kapt, C*I_kapt, label='blank kapton capillary, rescaled', s=2)
# plt.scatter(Q_import, I_import, label='sample', s=2)
# plt.scatter(Q_import, I_import - C*I_kapt, label='sample minus kapton', s=2)
# plt.xlim(n1,n2)
# plt.ylim(0, 17500)
# plt.xlabel(r'$q$ $(\AA ^{-1})$')
# plt.ylabel(r'$I(q)$')
# plt.legend(loc='upper right')
# plt.title('Background Subtraction')
# plt.show()
I_new = I_import - C*I_kapt
I_trunc = I_new[Q_import > n1]
Q_trunc = Q_import[Q_import > n1]
I_trunc = I_trunc[Q_trunc < n2]
Q_trunc = Q_trunc[Q_trunc < n2]
Form_Factor = correctness()
Q_arr = np.linspace(min(Q_trunc),max(Q_trunc),1501)
I_arr = np.interp(Q_arr,Q_trunc,I_trunc)
I_arr350 = I_arr 


filename = r"/Users/anwesha/Documents/Robinson Lab/PDF/tiff_base/A_5_CdS_bulk_20230616-144656_a0fe4e_primary-dk_sub_image-0.chi"
data = pd.read_csv(filename, sep=r"\s+", header=None, skiprows=4)
dataarr = data.to_numpy()
Q_import = dataarr[:,0]
I_import = dataarr[:,1]
# truncating I(q) to the usable q range [~0.6 - 26 invA from June 2023 BNL run]
C = 0.33
n1=1
n2=26
# plt.scatter(Q_kapt, C*I_kapt, label='blank kapton capillary, rescaled', s=2)
# plt.scatter(Q_import, I_import, label='sample', s=2)
# plt.scatter(Q_import, I_import - C*I_kapt, label='sample minus kapton', s=2)
# plt.xlim(n1,n2)
# plt.ylim(0, 17500)
# plt.xlabel(r'$q$ $(\AA ^{-1})$')
# plt.ylabel(r'$I(q)$')
# plt.legend(loc='upper right')
# plt.title('Background Subtraction')
# plt.show()
I_new = I_import - C*I_kapt
I_trunc = I_new[Q_import > n1]
Q_trunc = Q_import[Q_import > n1]
I_trunc = I_trunc[Q_trunc < n2]
Q_trunc = Q_trunc[Q_trunc < n2]
Form_Factor = correctness()
Q_arr = np.linspace(min(Q_trunc),max(Q_trunc),1501)
I_arr = np.interp(Q_arr,Q_trunc,I_trunc)
I_arrbulk = I_arr 









G_R324, B = G_R_generation(I_arr324,0,Form_Factor, 'k', 'Initial')
max324=np.max(G_R324)
G_R350, B = G_R_generation(I_arr350,0,Form_Factor, 'C1', 'Thiol')
max350=np.max(G_R350)
G_Rbulk, B = G_R_generation(I_arrbulk,0,Form_Factor, 'green', 'Bulk')
maxbulk=np.max(G_Rbulk)
r = linspace(0,20,4001)

fig, ax = plt.subplots(figsize=(8, 6))
plt.gcf().set_size_inches(9.75, 2.3)
ax.plot(r, G_R324 / max324, color='k', label='Initial')
ax.plot(r, G_R350 / max350, color='C1', label='Thiol')
ax.set_ylim(-1.1, 1.1)
ax.set_xlim(0,20)
ax.set_yticklabels([])
ax.set_yticks([])
ax.legend(loc="upper right", frameon=False)
ax.set_ylabel(r'$G(r)$')
ax.set_xlabel(r"Inter-atomic spacing ($\AA$)")
# fig.savefig(r'figures\initial_v_thiol_myprocessing', dpi=600, bbox_inches = "tight")


norm324 = G_R324 / max324
norm350 = G_R350 / max350

diff = norm324 - norm350


fig, [ax_top, ax_bottom] = plt.subplots(figsize=(8, 5),
                                        nrows=2,
                                        ncols=1,
                                        sharex=True,
                                        gridspec_kw={'height_ratios':[4,1]})

ax_top.plot(r, G_R324 / max324, color = 'k', label='initial')
ax_top.plot(r, G_R350 / max350, color = 'C1', label='thiol treated')
# ax_top.axvline(1.55, color='C0', ls='--', lw=1, label='C-C/C-O correlation')
ax_top.axvline(2.51, color='k', ls='--', lw=1, label='Cd-S correlation')
ax_top.axvline(4.06, color='grey', ls='--', lw=1, label='Cd-Cd, S-S correlation')
ax_bottom.plot(r,diff[:], color='grey')
# ax_bottom.axvline(1.55, color='C0', ls='--', lw=1)
ax_bottom.axvline(2.51, color='k', ls='--', lw=1)
ax_bottom.axvline(4.06, color='grey', ls='--', lw=1)
ax_bottom.set_xlim(1,20)
ax_top.legend(fontsize=10, loc="upper right")
ax_top.set_ylabel(r'$G(r)$')
ax_top.tick_params(axis='both', direction='in')
ax_bottom.tick_params(axis='both', direction='in')
ax_bottom.set_ylabel(r'$\Delta$ $G(r)$')
ax_bottom.set_xlabel(r"Inter-atomic spacing ($\AA$)")
# fig.savefig(r'figures\thiol_Gr_tweaked3_myprocessing.png', dpi=600, bbox_inches = "tight")
fig.tight_layout()


fig, [ax_top, ax_bottom] = plt.subplots(figsize=(8, 5),
                                        nrows=2,
                                        ncols=1,
                                        sharex=True,
                                        gridspec_kw={'height_ratios':[4,1]})

ax_top.plot(r, G_R324 / max324, color = 'k', label='initial')
ax_top.plot(r, G_R350 / max350, color = 'C1', label='thiol treated')
ax_top.plot(r, G_Rbulk / maxbulk, color = 'green', label='bulk')

# ax_top.axvline(1.55, color='C0', ls='--', lw=1, label='C-C/C-O correlation')
ax_top.axvline(2.51, color='k', ls='--', lw=1, label='Cd-S correlation')
ax_top.axvline(4.06, color='grey', ls='--', lw=1, label='Cd-Cd, S-S correlation')
ax_bottom.plot(r,diff[:], color='grey')
# ax_bottom.axvline(1.55, color='C0', ls='--', lw=1)
ax_bottom.axvline(2.51, color='k', ls='--', lw=1)
ax_bottom.axvline(4.06, color='grey', ls='--', lw=1)
ax_bottom.set_xlim(1,5)
# ax_top.legend(fontsize=10, loc="upper right")
ax_top.set_ylabel(r'$G(r)$')
ax_top.tick_params(axis='both', direction='in')
ax_bottom.tick_params(axis='both', direction='in')
ax_bottom.set_ylabel(r'$\Delta$ $G(r)$')
ax_bottom.set_xlabel(r"Inter-atomic spacing ($\AA$)")
# fig.savefig(r'figures\thiol_Gr_tweaked3_myprocessing_zoom.png', dpi=600, bbox_inches = "tight")
fig.tight_layout()


fig, [ax_top, ax_bottom] = plt.subplots(figsize=(5, 3.125),
                                        nrows=2,
                                        ncols=1,
                                        sharex=True,
                                        gridspec_kw={'height_ratios':[5,1]}, dpi=600)

ax_top.plot(r, G_R324 / max324, color = 'k', label='initial')
ax_top.plot(r, G_R350 / max350, color = 'C1', label='thiol treated')
# ax_top.axvline(1.55, color='C0', ls='--', lw=1, label='C-C/C-O correlation')
ax_top.axvline(2.51, color='k', ls='--', lw=1, label='Cd-S correlation')
ax_top.axvline(4.06, color='grey', ls='--', lw=1, label='Cd-Cd, S-S correlation')
ax_bottom.plot(r,diff[:], color='grey')
# ax_bottom.axvline(1.55, color='C0', ls='--', lw=1)
ax_bottom.axvline(2.51, color='k', ls='--', lw=1)
ax_bottom.axvline(4.06, color='grey', ls='--', lw=1)
ax_bottom.set_xlim(1,15)
# ax_top.legend(fontsize=10, loc="upper right")
# ax_top.set_ylabel(r'$G(r)$')
ax_top.tick_params(axis='both', direction='in')
ax_top.set_yticks([])
ax_bottom.tick_params(axis='both', direction='in')
# ax_bottom.set_ylabel(r'$\Delta$ $G(r)$')
# ax_bottom.set_xlabel(r"Inter-atomic spacing ($\AA$)")

ax_bottom.set_ylim(-0.75, 0.75)
ax_bottom.set_yticks([-0.5, 0, 0.5], labels=[])
ax_bottom.set_xticks([2.5, 5, 7.5, 10, 12.5, 15], labels=[])

fig.tight_layout()

plt.show()










