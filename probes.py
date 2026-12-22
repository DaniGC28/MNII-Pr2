import numpy as np
from matplotlib import pyplot as plt
from matplotlib.animation import FuncAnimation
from constants import R_t, R_p, R_e, theta_0
import astro
import funció_rajos_sol as frs


R_hist = astro.RK4()
s_hist, l_hist = astro.canviMarcSolTerra(R_hist)
x_1, y_1, z_1 = np.asarray(s_hist)[:, :3].T

g=np.genfromtxt('valor_de_gamma.csv', delimiter=';', filling_values=np.nan)
gamma = g[0]*np.pi/180

x_3=R_e / np.sqrt(1 + R_p**2/R_e**2 * np.tan(theta_0)**2) 
y_3=0
z_3=R_p**2/R_e**2 * x_3 * np.tan(theta_0)

N = len(s_hist)

P, deca, echo, comptador = frs.rajos_sol(x_1, y_1, z_1, x_3, y_3, z_3, gamma, N)

plt.plot(range(N-1), P)
plt.show()


# Separació per dies: el Sol fa una volta per dia en el marc de la Terra
n = len(P)  # funciona tant si P té mida N com N-1
phi = np.unwrap(np.arctan2(y_1[:n], x_1[:n]))
volta = np.round(phi/(2*np.pi))
dia = np.abs(volta - volta[0]).astype(int)        # canvia a mitjanit
hora = 12 - np.degrees(phi - 2*np.pi*volta)/15    # hora solar (0-24)

fig, ax = plt.subplots()
linia, = ax.plot([], [])
ax.set_xlim(0, 24)
ax.set_ylim(min(0, P.min()), 1.05*P.max() if P.max() > 0 else 1)
ax.set_xlabel("Hora solar")
ax.set_ylabel("Potència")


def actualitza(d):
    m = dia == d
    linia.set_data(hora[m], P[m])
    ax.set_title(f"Dia {d + 1}")
    return linia,


anim = FuncAnimation(fig, actualitza, frames=int(dia.max()) + 1,
                     interval=300, repeat=True)  # 1000 ms = 1 s per dia
plt.show()
