import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from scipy.optimize import curve_fit
from scipy.odr import ODR, Model, RealData
from scipy.stats import chi2
from exp1.script_lab2 import *

(V_c,dV_c, t), nomi = ott_dati("/mnt/c/Users/robyb/OneDrive - Università di Napoli Federico II/exp5.xlsx")

R= 47e3
C=2.2e-9
V_0= 5
t = t*1e-3
#STIMA RAPIDA DI TAU
V_1 = -3.279
dV_1= 0.1
V_2= 3.5
dV_2=0.1
t_1= 9.948e-3 #DA DETERMINARE IN LAB
t_2=10.111e-3

Dt = t_2 - t_1
L = np.log((V_0 - V_1)/(V_0 - V_2))

tau = Dt / L

dtau = (Dt / L**2) * np.sqrt(
    dV_1**2 / (V_0 - V_1)**2 +
    dV_2**2 / (V_0 - V_2)**2
)

print(f"tau vale: {tau}+-{dtau}")
#STIMA CON FIT DI TAU
y= np.log(1-(V_c/V_0))
dy = dV_c / (V_0 - V_c)
m, q, dm,dq, cov = fit_lin(t,y,dy)

retta_t =retta((m,q),t)
chi_tau= chi_quadro(retta_t, y, dy)
ngl = len(V_c) - 2
chi_rid, validità = valuta_fit(chi_tau, ngl)
if validità:
    print(f"il fit è buono e il chi2 vale {chi_tau}")
else:
    print(f"il fit non è buono e il chi2 vale {chi_tau}")

print(f"il coefficiente angolare m vale {m}+-{dm} e l'intercetta {q}+-{dq}")
tau_2 = np.abs(1/m)
dtau_2 = dm/m**2
print(f"la nuova stima di tau è {tau_2}+-{dtau_2}")

#STADIO INTEGRATORE
t1_quadra = 9.991e-3
t2_quadra = 9.995e-3
V1_quadra = 580e-6
dV1_quadra = 1.7e-5
V2_quadra = 173e-3
dV2_quadra = 5e-3
Area_q = (V_0*(t2_quadra-t1_quadra))/tau_2
dArea_q = Area_q * (dtau_2/tau_2)
t1_trig = 9.991e-3
t2_trig = 9.992e-3
B = 4.66
dB = 0.1
b= 1.55
db=0.05
V1_trig =-43e-3
dV1_trig= 1e-3
V2_trig = -10e-3
dV2_trig=0.3e-3
area_t = (B+b)*(t2_trig-t1_trig)*(1/(2*tau_2))
darea_t = np.sqrt(
    (((t2_trig - t1_trig)/(2*tau_2))*dB)**2 +
    (((t2_trig - t1_trig)/(2*tau_2))*db)**2 +
    (((B+b)*(t2_trig - t1_trig)/(2*tau_2**2))*dtau_2)**2
)

DV_ret= V2_quadra-V1_quadra
errore_diff_r= np.sqrt(dV2_quadra**2+dV1_quadra**2)
DV_trig =V2_trig-V1_trig
errore_diff_t = np.sqrt(dV2_trig**2+dV1_trig**2)
print(f"l'area rettangolare vale {Area_q:.3f}+- {dArea_q:.3f}, e la differenza vale{DV_ret:.3f}+-{errore_diff_r:.3f}")
print(f"l'area trapezioidale vale {area_t:.3f}+-{darea_t:.3f}, e la differenza vale {DV_trig:.3f}+-{errore_diff_t:.3f}")

plt.errorbar(t, y,yerr= dy, fmt="o", color="red", ecolor="black",
        capsize=2, elinewidth=0.8, markersize=5, alpha=0.85,label= "Dati sperimentali")
plt.plot(t,y, "k-")
plt.title("Fit lineare")
plt.ylabel("ln(1-(V_c/V_0))")
plt.xlabel("t(s)")
plt.grid(True, alpha= 0.3)
plt.show()