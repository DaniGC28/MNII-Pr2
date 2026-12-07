import numpy as np

def quof_fase_lluna(v_sol_terra,v_terra_lluna):
    dist_T_Sol = np.linalg.norm(v_sol_terra)
    dist_T_Lluna = np.linalg.norm(v_terra_lluna)
    prod_escalar = np.dot(v_sol_terra,v_terra_lluna)
    theta_k = np.arccos((prod_escalar)/(dist_T_Sol*dist_T_Lluna))
    return (1-np.cos(theta_k))/2

def vector_s_prima_font_lluna(v_terra_sol,v_terra_lluna,radi_lunar):
    v_sol_lluna = np.array(0,0,0)       # Vector que va del centre de la lluna a centre del sol
    for i in range(3):
        v_sol_lluna[i] = v_terra_sol[i] - v_terra_lluna[i]
    dist_Sol_Lluna = np.linalg.norm(v_sol_lluna)
    R = radi_lunar
    s_prima_abs = abs((-dist_Sol_Lluna + R)/(-2*(dist_Sol_Lluna/R) + 3))
    unitari_sol_lluna = np.array(0,0,0)     # Vector unitari de v_sol_lluna
    for i in range(3):
        unitari_sol_lluna[i] = v_sol_lluna[i]/dist_Sol_Lluna
    v_s_prima = np.array(0,0,0)             # Vector que va del centre de la lluna a s'
    for i in range(3):
        v_s_prima[i] = unitari_sol_lluna[i]*s_prima_abs
    v_s_prima_final = np.array(0,0,0)       # Vector que va del cetnre de la terra a s'
    for i in range(3):
        v_s_prima_final[i] = v_s_prima[i] + v_terra_lluna[i]
    return v_s_prima_final

