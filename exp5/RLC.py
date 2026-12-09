import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from scipy.optimize import curve_fit
from scipy.odr import ODR, Model, RealData
from scipy.stats import chi2
from exp1.script_lab2 import *

(Vi, dVi, t), nomi = ott_dati("/mnt/c/Users/robyb/OneDrive - Università di Napoli Federico II/exp5.xlsx", 1)

t= t* 1e-3
V0 = 5.32
dV0 = 0.16
V1_max = 11.10
dV_max = 0.3
def stima_Q(V_max, sigma_V_max, V_0, sigma_V_0):
    # 1. Calcolo del rapporto R e della sua incertezza
    R = V_max / V_0
    if not (1.0 < R < 3.0):
        raise ValueError(f"R = {R:.3f} fuori dal range sottosmorzato (1 < R < 3)")
    
    sigma_R = R * np.sqrt((sigma_V_max / V_max)**2 + (sigma_V_0 / V_0)**2)
    
    # 2. Calcolo analitico di Q
    L = np.log(2.0 / (R - 1.0))
    Q = 0.5 * np.sqrt(1.0 + (np.pi / L)**2)
    
    # 3. Propagazione dell'errore
    dQ_dR = (np.pi**2) / (4.0 * Q * (R - 1.0) * (L**3))
    sigma_Q = abs(dQ_dR) * sigma_R
    
    return Q, sigma_Q

print(f"La stima di Q risulta essere: {stima_Q(V1_max,dV_max,V0,dV0)}")

t1= 10.032e-3
t2 =10.220e-3
n = 2
dt = 0.083e-6
def omega_star_diretto(t_iniziale, t_finale, n_cicli, sigma_t):
    delta_T = t_finale - t_iniziale
    sigma_delta_T = np.sqrt(2) * sigma_t
    
    w_star = n_cicli * (2 * np.pi) / delta_T
    sigma_w_star = w_star * (sigma_delta_T / delta_T)
    return w_star, sigma_w_star

print(f"la stima di w* è {omega_star_diretto(t1,t2,n,dt)}")

v_infty = 5.32
dv_infty = 0.16
yi = np.abs(Vi-v_infty)
dyi = np.sqrt(dVi**2+dv_infty**2)
y_ln = np.log(yi)
dy_ln = np.abs(dyi/y_ln)

m,q,dm,dq ,cov = fit_lin(t, y_ln, dy_ln)

retta_t =retta((m,q),t)
chi_tau= chi_quadro(retta_t, y_ln, dy_ln)
ngl = len(Vi) - 2
chi_rid, validità = valuta_fit(chi_tau, ngl)
if validità:
    print(f"il fit è buono e il chi2 vale {chi_tau}")
else:
    print(f"il fit non è buono e il chi2 vale {chi_tau}")


Gamma = -2*m
dGamma = 2*dm
print(f"I parametri del fit sono: {m}+-{dm}, {q}+-{dq}")
print(f"La stima di gamma risulta essere: {Gamma}+-{dGamma}")

plt.errorbar(t, y_ln, yerr=dy_ln, fmt="o", color="red", ecolor="black",
        capsize=2, elinewidth=0.8, markersize=5, alpha=0.85,label ="differenza vi-v_∞")
plt.plot(t,y_ln, "k-")

plt.xlabel("t(s)")
plt.ylabel("ln|vi-v_∞|")
plt.grid(True, alpha = 0.3)
plt.title("andamento linearizzato dello  smorzamento")
plt.legend()
plt.show()