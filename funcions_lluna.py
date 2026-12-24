import numpy as np
# import matplotlib.pyplot as plt

def quof_fase_lluna(v_sol_terra,v_terra_lluna):
    theta_k = np.arccos((np.dot(v_sol_terra,v_terra_lluna))/(np.linalg.norm(v_sol_terra)*np.linalg.norm(v_terra_lluna)))
    return (1-np.cos(theta_k))/2

def vector_s_prima(v_terra_sol,v_terra_lluna,radi_lunar):
    v_lluna_sol = v_terra_sol - v_terra_lluna                               # Vector que va del centre de la lluna a centre del sol
    s_prima_abs = abs((-np.linalg.norm(v_lluna_sol) + radi_lunar)/(-2*(np.linalg.norm(v_lluna_sol)/radi_lunar) + 3))
    unitari_lluna_sol = v_lluna_sol/np.linalg.norm(v_lluna_sol)             # Vector unitari de v_sol_lluna
    v_s_prima_final = unitari_lluna_sol*s_prima_abs + v_terra_lluna         # Vector que va del cetnre de la terra a s'
    return v_s_prima_final

def punt_L_1(x_2, y_2, z_2, x_3, y_3, z_3, s_x, s_y, s_z, R_l):
    charlie_1=(x_3-s_x)**2 + (y_3-s_y)**2 + (z_3- s_z)**2 #Terme quadràtic
    charlie_2=2*(((x_3-x_2)*(x_3-s_x))+((y_3-y_2)*(y_3-s_y))+((z_3-z_2)*(z_3-s_z))) #Terme d'ordre 1
    charlie_3= -R_l**2+ (x_3-x_2)**2 + (y_3-y_2)**2 + (z_3-z_2)**2 #Terme d'ordre 0
    q_1= (-charlie_2 + np.sqrt((charlie_2**2)-(4*charlie_1*charlie_3)))/(2*charlie_1)
    q_2= (-charlie_2 - np.sqrt((charlie_2**2)-(4*charlie_1*charlie_3)))/(2*charlie_1)
    L_1= np.array([(x_3+q_1*(x_3-s_x)), (y_3+q_1*(y_3-s_y)), (z_3+q_1*(z_3- s_z))])
    L_2= np.array([(x_3+q_2*(x_3-s_x)), (y_3+q_2*(y_3-s_y)), (z_3+q_2*(z_3- s_z))])
    # return L_1, L_2
    return L_1 #La L_1 no té sentit físic, perquè no té sentit una q positiva.

def clausules_lluna(v_terra_lluna,v_terra_sol,v_s_prima_final,v_casa,radi_lluna,radi_terra,N_punts_en_recta_s_prima_casa):
    # Clàusula 1 : El feix atravessa la Lluna?
    v_lluna_sol = v_terra_sol - v_terra_lluna           # Vector que va des del centre de la lluna al centre del sol
    v_s_prima_casa = v_casa - v_s_prima_final           # Vector que va del punt s' fins a la casa
    v_lluna_s_prima = v_s_prima_final - v_terra_lluna   # Vector que va del centre de la lluna a s'
    theta_s = np.arccos(np.dot(v_lluna_sol,v_s_prima_casa)/(np.linalg.norm(v_lluna_sol)*np.linalg.norm(v_s_prima_casa)))
    x_T = radi_lluna**2/np.linalg.norm(v_lluna_sol)     # Punt des del centre de la lluna fins a la projecció en l'eix òptic del punt tangencial
    Delta_x = x_T - np.linalg.norm(v_lluna_s_prima)     # Punt des de s' cap a la projecció en l'eix òptic del punt tangencial
    y_T = np.sqrt(radi_lluna**2 - x_T**2)               # Punt que descriu la distància lateral del punt tangencial a l'eix òptic
    theta_T = np.arccos(Delta_x/(np.sqrt(Delta_x**2 + y_T**2))) # Amb Delta_x i y_t, podem calcular el vector S' --> T i trobar l'angle límit theta_T (angle límit):
    if theta_s <= theta_T:
        Clausula_1 = False    # El feix no atravessa la Lluna.
    else:
        Clausula_1 = True   # El feix atravessa la Lluna.
    # Clàusula 2 : El feix atravessa la Terra?
    unitari_s_prima_casa = v_s_prima_casa/np.linalg.norm(v_s_prima_casa)
    n_punts_recta = np.linspace(0,np.linalg.norm(v_s_prima_casa),N_punts_en_recta_s_prima_casa)
    u=np.ones(len(n_punts_recta)) 
    D = 10E4       # Constant de pronunciació
    for i in range(len(u)): u[i]=np.linalg.norm(v_s_prima_casa)*np.log(D*n_punts_recta[i] + 1)/(np.log(D*np.linalg.norm(v_s_prima_casa) + 1)) # u(x) = log(D*x + 1)*L/(log(DL+1))
    Clausula_2 = False  # Començem dient que no atravessa la terra fins trobar el contrari.
    for i in range(len(n_punts_recta)):
        punt_estudi = v_s_prima_final + unitari_s_prima_casa*u[i]
        if np.linalg.norm(punt_estudi) < radi_terra:
            Clausula_2 = True   # El feix atravessa la Terra
            break
    return Clausula_1,Clausula_2

# utilitzar spicy.stats.expon.pdf

# Funció vector_s_prima abans d'optimitzar:

# def vector_s_prima(v_terra_sol,v_terra_lluna,radi_lunar):
#     v_lluna_sol = [0,0,0]       # Vector que va del centre de la lluna a centre del sol
#     for i in range(3):
#         v_lluna_sol[i] = v_terra_sol[i] - v_terra_lluna[i]
#     v_lluna_sol = np.array(v_lluna_sol)
#     dist_lluna_sol = np.linalg.norm(v_lluna_sol)
#     R = radi_lunar
#     s_prima_abs = abs((-dist_lluna_sol + R)/(-2*(dist_lluna_sol/R) + 3))
#     unitari_lluna_sol = [0,0,0]     # Vector unitari de v_sol_lluna
#     for i in range(3):
#         unitari_lluna_sol[i] = v_lluna_sol[i]/dist_lluna_sol
#     unitari_lluna_sol = np.array(unitari_lluna_sol)
#     v_s_prima = [0,0,0]             # Vector que va del centre de la lluna a s'
#     for i in range(3):
#         v_s_prima[i] = unitari_lluna_sol[i]*s_prima_abs
#     v_s_prima = np.array(v_s_prima)
#     v_s_prima_final = [0,0,0]       # Vector que va del cetnre de la terra a s'
#     for i in range(3):
#         v_s_prima_final[i] = v_s_prima[i] + v_terra_lluna[i]
#     v_s_prima_final = np.array(v_s_prima_final)
#     return v_s_prima_final

# Funció clausules_lluna abans d'optimitzar:

# def clausules_lluna(v_terra_lluna,v_terra_sol,v_s_prima_final,v_casa,radi_lluna,radi_terra,N_punts_en_recta_s_prima_casa):
#     # Clàusula 1 : El feix atravessa la Lluna?
#     v_lluna_sol = [0,0,0]       # Vector que va del centre de la lluna a centre del sol.
#     for i in range(3):
#         v_lluna_sol[i] = v_terra_sol[i] - v_terra_lluna[i]
#     v_lluna_sol = np.array(v_lluna_sol)
#     v_s_prima_casa = [0,0,0]   # Vector que va des de s' a la casa.
#     for i in range(3):
#         v_s_prima_casa[i] = v_casa[i] - v_s_prima_final[i]
#     v_s_prima_casa = np.array(v_s_prima_casa)
#     v_lluna_s_prima = [0,0,0]   # Vector que va del centre de la lluna a s'
#     for i in range(3):
#         v_lluna_s_prima[i] = v_s_prima_final[i] - v_terra_lluna[i]
#     v_lluna_s_prima = np.array(v_lluna_s_prima)
#     norma_v_lluna_s_prima = np.linalg.norm(v_lluna_s_prima)
#     norma_v_lluna_sol = np.linalg.norm(v_lluna_sol)
#     norma_v_s_prima_casa = np.linalg.norm(v_s_prima_casa)
#     prod_escalar_1 = np.dot(v_lluna_sol,v_s_prima_casa)
#     theta_s = np.arccos(prod_escalar_1/(norma_v_lluna_sol*norma_v_s_prima_casa))
#     # Angle límit
#     x_T = radi_lluna**2/norma_v_lluna_sol   # Punt des del centre de la lluna fins a la projecció en l'eix òptic del punt tangencial
#     Delta_x = x_T - norma_v_lluna_s_prima   # Punt des de s' cap a la projecció en l'eix òptic del punt tangencial
#     y_T = np.sqrt(radi_lluna**2 - x_T**2)   # Punt que descriu la distància lateral del punt tangencial a l'eix òptic
#     # amb Delta_x i y_t, podem calcular el vector S' --> T i trobar l'angle límit theta_T:
#     theta_T = np.arccos(Delta_x/(np.sqrt(Delta_x**2 + y_T**2)))
#     if theta_s <= theta_T:
#         Clausula_1 = False    # El feix no atravessa la Lluna.
#     else:
#         Clausula_1 = True   # El feix atravessa la Lluna.
#     # Clàusula 2 : El feix atravessa la Terra?
#     unitari_s_prima_casa = np.array([0,0,0])
#     for i in range(3):
#         unitari_s_prima_casa[i] = v_s_prima_casa[i]/norma_v_s_prima_casa
#     n_punts_recta = np.linspace(0,norma_v_s_prima_casa,N_punts_en_recta_s_prima_casa)
#     u=np.ones(len(n_punts_recta))
#     # u(x) = log(D*x + 1)*L/(log(DL+1))
#     D = 10E4       # Constant de pronunciació
#     for i in range(len(u)): u[i]=norma_v_s_prima_casa*np.log(D*n_punts_recta[i] + 1)/((D*norma_v_s_prima_casa + 1))
#     Clausula_2 = False  # Començem dient que no atravessa la terra fins trobar el contrari.
#     for i in range(len(n_punts_recta)):
#         punt_estudi = [0,0,0]
#         for j in range(3):
#             punt_estudi[j] = v_s_prima_final[j] + unitari_s_prima_casa[j]*u[i]
#         punt_estudi = np.array(punt_estudi)
#         norma_punt_estudi = np.linalg.norm(punt_estudi)
#         if norma_punt_estudi < radi_terra:
#             Clausula_2 = True   # El feix atravessa la Terra
#             break
#     return Clausula_1,Clausula_2

# Prova de que la recta de la condicio_2 funciona

# v_s_prima_final = np.array([10,0,10])
# v_casa = np.array([-1,-1,-1])

# v_s_prima_casa = [0,0,0]
# for i in range(3):
#     v_s_prima_casa[i] = v_casa[i] - v_s_prima_final[i]
# v_s_prima_casa = np.array(v_s_prima_casa)
# norma_v_s_prima_casa = np.linalg.norm(v_s_prima_casa)
# n_punts_recta = np.linspace(0,norma_v_s_prima_casa,100)
# unitari_s_prima_casa = [0,0,0]
# for i in range(3):
#     unitari_s_prima_casa[i] = v_s_prima_casa[i]/norma_v_s_prima_casa
# unitari_s_prima_casa = np.array(unitari_s_prima_casa)
# fig = plt.figure(figsize=(10,10))
# ax = fig.add_subplot(projection="3d")
# punts_x = np.zeros(len(n_punts_recta))
# punts_y = np.zeros(len(n_punts_recta))
# punts_z = np.zeros(len(n_punts_recta))
# for i in range(len(n_punts_recta)):
#     punt_estudi = [0,0,0]
#     for j in range(3):
#         punt_estudi[j] = v_s_prima_final[j] + unitari_s_prima_casa[j]*n_punts_recta[i]
#     punt_estudi = np.array(punt_estudi)
#     punts_x[i] = punt_estudi[0]
#     punts_y[i] = punt_estudi[1]
#     punts_z[i] = punt_estudi[2]
# ax.scatter(punts_x,punts_y,punts_z, label="recta")
# ax.scatter(10,0,10, label="s'")
# ax.scatter(-1,-1,-1, label = "casa")
# ax.set_xlabel('x')
# ax.set_ylabel('y')
# ax.set_zlabel('z')
# plt.show()
