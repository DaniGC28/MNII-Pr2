import numpy as np
import astro
from constants import l0, t0, theta_0, I, I_0, R_t, R_l, R_casa, refugi_h, R_e, R_p
import funció_rajos_sol as frs
import funció_rajos_lluna as frl
import funcions_lluna as fl
import funcions_absorcio as fa

def extracció_de_dades(list, index):
    resposta=[]
    for i in list:
        resposta.append((i[index]))
    return resposta


#Fitxer de resultats
# fitxer=open("Potencia.csv", 'w')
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

P=np.zeros(N-1)
P_s, llista_2, llista_k_1, comptador_2=frs.rajos_sol(x_1, y_1, z_1, x_3, y_3, z_3, gamma, N)
P_l1, S_prima, L, llista_3, comptador_3=frl.funció_1(x_1, y_1, z_1, x_2, y_2, z_2, x_3, y_3, z_3, N)
P_l2, llista_4, llista_k_2, comptador_4, comptador_5=frl.funció_2(x_1, y_1, z_1, x_2, y_2, z_2, x_3, y_3, z_3, L, S_prima, N, gamma, P_l1)

for k in range(len(llista_2)):
    if llista_2[k]==1:
        print(f"Error: en instant {k} la potència del sol és negativa")
    if llista_3[k]==1:
        print(f"Error: en instant {k} la potència 1 de la lluna és negativa")
    if llista_3[k]==1:
        print(f"Error: en instant {k} la potència 2 de la lluna és negativa")
for i in range(N-1):
    P[i]=P_s[i] + P_l2[i]

np.savetxt("Potencia_sol.csv", P_s, delimiter=";")
np.savetxt("Potencia_lluna.csv", P_l2, delimiter=";")

print(comptador_3/N, comptador_3, N)
print(comptador_4)
print(comptador_5[0])
for i in range(1, N-1):
    if comptador_5[1][i]!=0:
        print(f"Error en el comptador 5, iteració {i}")

print("P total=",sum(P),"(normalitzat)")

for k in range(len(llista_k_1)):
    if llista_k_1[k]==0:
        print(f"Error: en instant {k} la K és zero en la llista sol.")
    if llista_k_2[k]==0:
        print(f"Error: en instant {k} la K és zero en la llista lluna")
np.savetxt("Potencia.csv", P, delimiter=";")