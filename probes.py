import numpy as np
from constants import R_t
# import matplotlib.pyplot as plt
# import scipy.stats as ss

# x=np.linspace(0, 1, 10**3)
# f=ss.expon.pdf(x, loc=-1, scale=1)

# plt.figure(figsize=(8,6))
# plt.scatter(x, f)
# plt.show()

# Prova clausula 2 lluna

v_casa = np.array([R_t/np.sqrt(2),0,R_t/np.sqrt(2)])
v_s_prima_final = np.array([-R_t*60/np.sqrt(2),0,0])
v_s_prima_casa = v_casa - v_s_prima_final

unitari_s_prima_casa = v_s_prima_casa/np.linalg.norm(v_s_prima_casa)
n_punts_recta = np.linspace(0,np.linalg.norm(v_s_prima_casa),100)
u=np.ones(len(n_punts_recta)) 
D = 10E4       # Constant de pronunciació
for i in range(len(u)): u[i]=np.linalg.norm(v_s_prima_casa)*np.log(D*n_punts_recta[i] + 1)/(np.log(D*np.linalg.norm(v_s_prima_casa) + 1)) # u(x) = log(D*x + 1)*L/(log(DL+1))
Clausula_2 = False  # Començem dient que no atravessa la terra fins trobar el con
for i in range(len(n_punts_recta)):
    punt_estudi = v_s_prima_final + unitari_s_prima_casa*u[i]
    print(str(i+1),np.linalg.norm(punt_estudi),R_t,Clausula_2)
    if np.linalg.norm(punt_estudi) < R_t:
        Clausula_2 = True   # El feix atravessa la Terra
        print(str(i+1),np.linalg.norm(punt_estudi),R_t,Clausula_2)
        break
           