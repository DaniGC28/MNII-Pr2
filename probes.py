import numpy as np
from matplotlib import pyplot as plt
from matplotlib.animation import FuncAnimation
from constants import R_t, R_p, R_e, theta_0, R_l
import astro
import funció_rajos_sol as frs
import funcions_lluna as fl


def extracció_de_dades(list, index):
    resposta=[]
    for i in list:
        resposta.append((i[index]))
    return resposta

# R_hist = astro.RK4()
# s_hist, l_hist = astro.canviMarcSolTerra(R_hist)
# x_1, y_1, z_1 = np.asarray(s_hist)[:, :3].T

# g=np.genfromtxt('valor_de_gamma.csv', delimiter=';', filling_values=np.nan)
# gamma = g[0]*np.pi/180

# x_3=R_e / np.sqrt(1 + R_p**2/R_e**2 * np.tan(theta_0)**2) 
# y_3=0
# z_3=R_p**2/R_e**2 * x_3 * np.tan(theta_0)

# N = len(s_hist)

# P, deca, echo, comptador = frs.rajos_sol(x_1, y_1, z_1, x_3, y_3, z_3, gamma, N)

# plt.plot(range(N-1), P)
# plt.show()


# # Separació per dies: el Sol fa una volta per dia en el marc de la Terra
# n = len(P)  # funciona tant si P té mida N com N-1
# phi = np.unwrap(np.arctan2(y_1[:n], x_1[:n]))
# volta = np.round(phi/(2*np.pi))
# dia = np.abs(volta - volta[0]).astype(int)        # canvia a mitjanit
# hora = 12 - np.degrees(phi - 2*np.pi*volta)/15    # hora solar (0-24)

# fig, ax = plt.subplots()
# linia, = ax.plot([], [])
# ax.set_xlim(0, 24)
# ax.set_ylim(min(0, P.min()), 1.05*P.max() if P.max() > 0 else 1)
# ax.set_xlabel("Hora solar")
# ax.set_ylabel("Potència")


# def actualitza(d):
#     m = dia == d
#     linia.set_data(hora[m], P[m])
#     ax.set_title(f"Dia {d + 1}")
#     return linia,


# anim = FuncAnimation(fig, actualitza, frames=int(dia.max()) + 1,
#                      interval=300, repeat=True)  # 1000 ms = 1 s per dia
# plt.show()



g=np.genfromtxt('valor_de_gamma.csv', delimiter=';', filling_values=np.nan)

R_hist= astro.RK4()
s_hist, l_hist= astro.canviMarcSolTerra(R_hist)


gamma=g[0]*np.pi/180
x_1=extracció_de_dades(s_hist, 0)
y_1=extracció_de_dades(s_hist, 1)
z_1=extracció_de_dades(s_hist, 2)

x_2=extracció_de_dades(l_hist, 0)
y_2=extracció_de_dades(l_hist, 1)
z_2=extracció_de_dades(l_hist, 2)



x_3=R_e / np.sqrt(1 + R_p**2/R_e**2 * np.tan(theta_0)**2) 
y_3=0
z_3=R_p**2/R_e**2 * x_3 * np.tan(theta_0)

N=len(x_1)
if len(x_1)!=len(x_2):
    print("Error en longitud de llistes posicions sol-lluna")
    exit()


S_prima= [np.ones(3) for _ in range(N)]
P_l=np.zeros(N)
L=[np.ones(3) for _ in range(N)]
comptador_3=0
for i in range (N):
    v_sol=np.array([x_1[i], y_1[i], z_1[i]])
    v_lluna=np.array([x_2[i], y_2[i], z_2[i]])
    r=np.array([x_3, y_3, z_3])
    S_prima[i][0], S_prima[i][1], S_prima[i][2]=fl.vector_s_prima(v_sol, v_lluna, R_l)
    L_1, L_2=fl.punt_L_1(x_1[i], y_1[i], z_1[i], x_2[i], y_2[i], z_2[i], S_prima[i][0], S_prima[i][1], S_prima[i][2], R_l)
    dist_1= np.linalg.norm(L_1- v_sol)
    dist_2= np.linalg.norm(L_2-v_sol)
    b_1=True
    if dist_1!=dist_2:
        print(f"Error, les distàncies entre L_1 i L_2 del sol en la partició {i} són diferents.")
        b_1=False
        
    if not b_1: print("Huge error")