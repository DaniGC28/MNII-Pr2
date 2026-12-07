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
        v_s_prima[i] = unitari_sol_lluna*s_prima_abs
    v_s_prima_final = np.array(0,0,0)       # Vector que va del cetnre de la terra a s'
    for i in range(3):
        v_s_prima_final[i] = v_s_prima[i] + v_terra_lluna[i]
    return v_s_prima_final


def punt_L_1(x_2, y_2, z_2, x_3, y_3, z_3, s_x, s_y, s_z, R_l):
    charlie_1=(x_3-s_x)**2+(y_3-s_y)**2+ (z_3-s_z)**2 #terme de segon ordre
    charlie_2=2*(((x_3-x_2)*(x_3-s_x))+ ((y_3-y_2)*(y_3-s_y)) + ((z_3-z_2)*(z_3-s_z))) #terme d'ordre 1
    charlie_3=((x_3-x_2)**2+(y_3-y_2)**2+ (z_3-z_2)**2)-(R_l**2)
    q_1=(-charlie_2-np.sqrt(charlie_2**2 + (4*charlie_1*charlie_3)))/(2*charlie_1)
    q_2=(-charlie_2+np.sqrt(charlie_2**2 + (4*charlie_1*charlie_3)))/(2*charlie_1)
    L_11=np.array([(x_3+(q_1*(x_3-s_x))), (y_3+(q_1*(y_3-s_y))) , (z_3+(q_1*(z_3-s_z))) ])
    L_12=np.array([(x_3+(q_2*(x_3-s_x))), (y_3+(q_2*(y_3-s_y))) , (z_3+(q_2*(z_3-s_z))) ])
    return L_11, L_12