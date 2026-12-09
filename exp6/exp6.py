import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from scipy.optimize import curve_fit
from scipy.odr import ODR, Model, RealData
from scipy.stats import chi2
from exp1.script_lab2 import *

# ==============================================================================
# 1B. MISURA DELLA VELOCITA' DI PROPAGAZIONE DEI SEGNALI (Delta_t vs L)
# ==============================================================================
print("\n--- 1B. MISURA VELOCITA' DI PROPAGAZIONE ---")

# Combinazioni possibili di differenze di lunghezza L con cavi da 1m, 2m, 4m (due per tipo)
# Es: 1m, 2m, 3m, 4m, 5m, 6m, 7m
L = np.array([4.0, 6, 8, 10, 12])  # [m]        # Incertezza lunghezza ~ 1 cm uniforme

# Tempi di ritardo misurati [s] (v_attesa ~ 0.66 * c ~ 1.98e8 m/s -> 1/v ~ 5.05 ns/m)
dt = np.array([14.5, 24.0, 34.9, 44.1, 55.3]) * 1e-9
      # Incertezza lettura cursori oscilloscopio

# Fit lineare (Delta_t = m * L + q, dove m = 1/v)
m, q, dm, dq, _ = fit_lin(L, dt,np.ones_like(dt))
dt_teo = retta((m,q),L)


# Valutazione bontà del fit
residui= dt-dt_teo
nu = len(L) - 2
sigma_dt = np.sqrt(np.sum(residui**2) / nu)
ddt_post = sigma_dt * np.ones_like(dt)
m, q, dm, dq, _ = fit_lin(L, dt, ddt_post)


chi2_val = chi_quadro(dt_teo, dt,ddt_post)
chi2_rid, esito = valuta_fit(chi2_val, nu)

# Calcolo velocità di propagazione v = 1/m e propagazione dell'errore dv = dm / m^2
v_mis = 1.0 / m
dv_mis = dm / (m**2)

# Confronto con il valore teorico per cavo coassiale RG58 (u/c = 0.66)
c_luce = 2.99792458e8
v_teo = 0.66 * c_luce
t_cons = consistenza(v_mis, v_teo, dv_mis, 0)

print(f"Coefficiente angolare m (1/v): ({m*1e9:.3f} +/- {dm*1e9:.3f}) ns/m")
print(f"Intercetta q: ({q*1e9:.3f} +/- {dq*1e9:.3f}) ns")
print(f"Chi2: {chi2_val:.2f} | Fit accettabile (alpha=0.05): {esito}, ngl= {nu}")
print(f"Velocità misurata v: ({v_mis/1e8:.4f} +/- {dv_mis/1e8:.4f}) x 10^8 m/s (v/c = {v_mis/c_luce:.3f})")
print(f"Test di consistenza con v_teo (0.66 c): t = {t_cons:.2f}")

# Grafico Fit + Residui normalizzati
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 6), sharex=True, gridspec_kw={"height_ratios": [3, 1]})

ax1.errorbar(L, dt * 1e9, yerr=ddt_post , fmt="o", color="black", label="Dati sperimentali")
ax1.plot(L, dt_teo * 1e9, color="tab:red", label=f"Fit lineare: $v = ({v_mis/1e8:.2f} \\pm {dv_mis/1e8:.2f})\\cdot 10^8$ m/s")
ax1.set_ylabel(r"Ritardo $\Delta t$ [ns]")
ax1.set_title("Misura della velocità di propagazione su cavo coassiale")
ax1.grid(True, alpha=0.3)
ax1.legend()


ax2.axhline(0, color="gray", linestyle="--")
ax2.errorbar(L, residui*1e9, yerr=ddt_post*1e9, fmt="o", color="black")
ax2.set_xlabel("Differenza di lunghezza $L$ [m]")
ax2.set_ylabel("Residui [ns].")
ax2.grid(True, alpha=0.3)

plt.tight_layout()
plt.show()
