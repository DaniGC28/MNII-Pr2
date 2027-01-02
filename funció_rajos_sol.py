import numpy as np
from constants import theta_0, R_t, I_0, l0, y_atm, k_total, refugi_h, R_e, R_p
import funcions_absorcio as fa

"""
MAPA:
Les següents mesures d'altures i posicions de muntanyes s'han extret de Google Earth.
"""
phi_prima=[]
var_phi_prima=[]
Delta_phi=np.radians(3.5)

#Sud (pedraforca):
phi_1=-np.arccos(19.5/30)
phi_2= -np.arccos(19.5/21)
phi_prima.append(phi_1); phi_prima.append(phi_2)
var_phi_1=-np.arctan(1200/(40E3))
var_phi_prima.append(var_phi_1)

#Sud-est:
phi_3=np.arccos(16/18.2)
phi_4=np.arccos(16/22.35)
var_phi_2=-np.arctan(200/(20.8E3))
phi_prima.append(phi_3); phi_prima.append(phi_4)
var_phi_prima.append(var_phi_2)

#Est:
phi_5=np.arccos(8.5/28.88)-Delta_phi
phi_6=np.arccos(8.5/28.88) +Delta_phi
var_phi_3=np.arctan(440/(28.8E3))
phi_prima.append(phi_5); phi_prima.append(phi_6)
var_phi_prima.append(var_phi_3)

# #Sud-oest:
# phi_7=-np.arccos(19.5/40)-Delta_phi
# phi_8=-np.arccos(19.5/40) +Delta_phi
# var_phi_4=-np.arctan(1200/(40E3))
# phi_prima.append(phi_7); phi_prima.append(phi_8)
# var_phi_prima.append(var_phi_4)

# Oest:
phi_9=np.arccos(5.2/5.5)-Delta_phi- (np.pi/2)
phi_10=np.arccos(5.2/5.5) +Delta_phi- (np.pi/2)
var_phi_5=np.arctan(500/(5.5E3))
phi_prima.append(phi_9); phi_prima.append(phi_10)
var_phi_prima.append(var_phi_5)

temp=[]
for p in var_phi_prima:
    temp.append((np.pi/2)-p)
var_phi_prima=temp.copy()

angle_màxim=(np.pi/2)+np.arctan(1500/(50E3)) #Hem aproximat, segons Google Earth, que l'oritzó està marcat a 50 km a la rodona, si no hi ha muntanyes

def mapa(alfa, tau):
    b4=True #Els rajos no incideixen des d'un angle més gran al de 90º
    b5=True #Eina matemàtica per descriure si hem modificat b4. True= No modificat
    for k in range(len(var_phi_prima)):
        if tau>phi_prima[2*k] and tau< phi_prima[(2*k)+1]:
            if alfa>var_phi_prima[k] and b5:
                b4=False
                b5=False
    if b5 and (alfa>angle_màxim):
        b4=False

    return b4


def rajos_sol(x_1, y_1, z_1, x_3, y_3, z_3, gamma, N):
    P_s=np.zeros(N-1)
    cos_theta_0 = np.cos(theta_0)
    comptador_2=0
    for i in range(N-1):
        cos_theta_1=(np.sqrt((x_1[i]**2)+ (y_1[i]**2)))/(np.sqrt((x_1[i]**2)+ (y_1[i]**2)+ (z_1[i]**2)))
        d=np.sqrt(((x_1[i]-x_3)**2)+((y_1[i]-y_3)**2)+((z_1[i]-z_3)**2))
        v_sc=np.array([-x_1[i]+ x_3, -y_1[i]+ y_3, -z_1[i]+z_3]) #vector de sol a casa
        r=np.array([x_3, y_3, z_3])

        #Delta 1
        phi=np.arctan(y_1[i]/x_1[i])
        v_11=np.array([(y_1[i]/np.sin(phi)), 0, z_1[i]])
        v_13=np.array([x_3, y_3, z_3])
        v_12=np.array([(y_1[i]/np.sin(phi))-x_3, 0, z_1[i]-z_3])
        epsilon_1=np.arccos((np.dot(v_13, v_12))/(np.linalg.norm(v_13)*np.linalg.norm(v_12)))
        delta_1=(np.pi/2)-epsilon_1

        #Delta 2
        v_21=np.array([(x_1[i]*(cos_theta_0/cos_theta_1)), (y_1[i]*(cos_theta_0/cos_theta_1)), 0])
        v_23=np.array([x_3, 0, 0])
        v_22=np.array([(x_1[i]*cos_theta_0/cos_theta_1-x_3),(y_1[i]*cos_theta_0/cos_theta_1),0])
        epsilon_2=np.arccos((np.dot(v_23, v_22))/(np.linalg.norm(v_23)*np.linalg.norm(v_22)))
        delta_2=(np.pi/2)-epsilon_2


        v_5=np.array([x_1[i]- x_3, y_1[i]- y_3, z_1[i]-z_3])
        v_perp=np.array([np.cos(theta_0), 0, np.sin(theta_0)])
        alfa=np.arccos(np.dot(v_5, v_perp)/(np.linalg.norm(v_5)*np.linalg.norm(v_perp)))

        v_s = np.array([np.sin(theta_0), 0, -np.cos(theta_0)])  # sud
        v_e = np.array([0, 1, 0])     # est. És un menys, perquè el gir positiu és antihorari. Per tant, va de nombres positius en tau=0 fins a nombres negatius en tau=pi.
        tau = np.arctan2(np.dot(v_5, v_e), np.dot(v_5, v_s))

        condició_1= mapa(alfa, tau)
        vector_n=np.array([(np.cos(gamma)*v_perp[0])+(np.sin(gamma)*v_perp[2]),0,  -(np.sin(gamma)*v_perp[0])+(np.cos(gamma)*v_perp[2])])
        condició_2=(np.dot(v_5, vector_n))/(np.linalg.norm(v_5)*np.linalg.norm(vector_n))
        
        llista_2=np.zeros(N)
        llista_k_1=np.ones(N)
        if (condició_1) and (condició_2>0):
            #Potència
            # P[i]=(2*np.cos(delta_1-gamma)*np.sin(delta_2))/(d**2)
            deca, echo, K=fa.absorcio(r, v_sc, R_t+refugi_h, y_atm, k_total)
            llista_k_1[i]=K
            P_s[i]+=(K/(2*np.pi*(d**2)))*((np.cos(epsilon_2))**2)*((np.sin(delta_1+gamma))**2)
            if P_s[i]<0:
                llista_2[i]=1
            comptador_2+=1
    for i in range(N-1):
        P_s[i]=P_s[i]*I_0/(l0**2)
    return P_s, llista_2, llista_k_1, comptador_2