# NGC 315 15GHz VLBA Jet Collimation
# Copyright (c) 2026 Saran Kumar

import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy import units as u
from scipy.stats import norm
from scipy.optimize import curve_fit
from scipy import constants as c

with fits.open('Black Hole Jet/Data/0055+300rot.fits') as hdul:
    data = hdul[0].data.copy()
    header = hdul[0].header.copy()
    
pixel = (header["CDELT2"] * u.deg).to(u.mas).value #Pixel Size
bmaj = (header["BMAJ"] * u.deg).to(u.mas).value # Major Axis
z = 0.01648 ## Redshfit
H0 = 71
Scale = c.c*z/(H0*(1+z)**2*206.265)/1000
print(Scale)



rms_n = (header["NOISE"])
snr = rms_n * 5 ## Signal to Noise Cutoff

sds = []
x_axis = []
serr = []
fwhm = []
W = []

def gaussian (x,mean,sd,weight):
    return weight* norm.pdf(x,mean,sd)

i = header["CRPIX1"]+10 ## +10 to avoid the inner core region
vert = data[:,i]
## Take vertical slice along the jet and calcilate their Standard deviation
while max(vert) >= snr:
    x = np.linspace(0, header["NAXIS1"] ,len(vert))
    initial_guess = (np.argmax(vert), 1 , max(vert) )
    params,pcov= curve_fit(gaussian, x, vert, p0=initial_guess,sigma=np.full_like(vert, rms_n) ) 
    sd= params[1]*pixel
    fwhm.append(sd * 2*np.sqrt(2*np.log(2)))
    W = np.append(W,np.sqrt(fwhm[-1]**2 - bmaj**2))
    sds.append(sd)
    serr.append(np.sqrt(np.diagonal(pcov))[1]*pixel)
    x_axis.append(i)
    i = i + 1
    vert = data[:,i]

ferr = np.multiply(serr, 2 * np.sqrt(2*np.log(2)))
werr = np.multiply(np.divide(fwhm,W),ferr)

section1 = 3.2
section2 = 4.2  # Moment the SD plot changes
z = (np.array(x_axis) - header["CRPIX1"]) * pixel
params, pcov = curve_fit((lambda z,k,w0:w0*z**k),z[z <= section1],W[z <= section1],p0=(0.1,0.1),sigma=werr[z <= section1])
perr = np.sqrt(np.diag(pcov))
k1,w01 = params
k1r = perr[0]

params, pcov = curve_fit(lambda z_val, k, w0: w0 * ((z_val / section2) ** k),z[z >= section2],W[z >= section2],p0=(0.1,W[z >= section2][0]),sigma=werr[z >= section2])
perr = np.sqrt(np.diag(pcov))
k2,w02 = params
k2r = perr[0]



fig = plt.figure(figsize=(10, 8),layout="constrained", )
plt.suptitle('NGC 315 15 GHz VLBA Jet Collimation',size=20)
ax1 = plt.subplot2grid((3, 3), (0, 0),colspan=3) 
ax2 = plt.subplot2grid((3, 3), (1, 0),colspan=3)  
ax3 = plt.subplot2grid((3, 3), (2, 0),colspan=3)  

 
ax1.errorbar(z,sds, yerr=serr)
ax1.set_title('Core Distance vs. Standard Deviation')
ax1.set_xlabel('Core Distance (mas)')
ax1.set_ylabel('Standard Deviation (mas) ')
ax1.axvline(section1, linestyle='--', color='grey', label=f'Collimation Break')
ax1.axvline(section2, linestyle='--', color='grey')
ax1.grid()

ax2.errorbar(z ,fwhm, yerr=ferr)
ax2.set_title('Core Distance vs. Observed FWHM')
ax2.set_xlabel('Core Distance (mas)')
ax2.set_ylabel('FWHM (mas) ')
ax2.axvline(section1, linestyle='--', color='grey', label=f'Collimation Break')
ax2.axvline(section2, linestyle='--', color='grey')
ax2.set_yscale('log')
ax2.set_xscale('log')
ax2.grid()
    
ax3.plot(z ,W,'x--', color='green')
ax3.plot(z[z <= section1] ,w01*z[z <= section1]**k1, label=f'k={k1:.2f} +/- {k1r:.2f}', color ='orange')
ax3.plot(z[z >= section2] , w02 * ((z[z >= section2] / section2) ** k2), label=f'k={k2:.2f} +/- {k2r:.2f}', color='red')
ax3.axvline(section1, linestyle='--', color='grey', label=f'Collimation Break')
ax3.axvline(section2, linestyle='--', color='grey')
ax3.set_title('Z against W')
ax3.set_xlabel('Core Distance (mas)')
ax3.set_ylabel('Deconvolved Width W (mas)')
ax3.set_yscale('log')
ax3.set_xscale('log')
ax3.legend(fontsize=10)
ax3.grid()

print(
    f"(z < {section1} mas, {(section1 * Scale):.2f} pc ): Power-law index k1 = {k1:.2f} +/- {k1r:.2f}, W0 = {w01:.2f} \n"
    f"(z > {section2} mas, {(section2 * Scale):.2f} pc) : Power-law index k2 = {k2:.2f} +/- {k2r:.2f}, W0 = {w02:.2f}"
)
fig.savefig(f"Black Hole Jet/Collimation.png")