import numpy as np
from constants import theta_0, R_t, I_0, l0, y_atm, k_total, refugi_h, R_e, R_p
import funcions_absorcio as fa


def rajos_sol(x_1, y_1, z_1, x_3, y_3, z_3, gamma, N):
    P_s=np.zeros(N-1)
    cos_theta_0 = np.cos(theta_0)
    for i in range(N-1):
        cos_theta_1=(np.sqrt((x_1[i]**2)+ (y_1[i]**2)))/(np.sqrt((x_1[i]**2)+ (y_1[i]**2)+ (z_1[i]**2)))
        d=np.sqrt(((x_1[i]-x_3)**2)+((y_1[i]-y_3)**2)+((z_1[i]-z_3)**2))
        v_sc=np.array([x_1[i]- x_3, y_1[i]- y_3, z_1[i]-z_3]) #sol casa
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

        v_5=np.array([x_1[i]-x_3, y_1[i]-y_3, z_1[i]-z_3])
        v_perp=np.array([np.cos(theta_0), 0, -np.sin(theta_0)])
        vector_n=np.array([(np.cos(gamma)*v_perp[0])-(np.sin(gamma)*v_perp[2]),0,  (np.sin(gamma)*v_perp[0])+(np.cos(gamma)*v_perp[2])])
        condició_1= np.sqrt((R_t**2-y_1[i]**2-z_1[i]**2+np.sqrt((y_1[i]**2+z_1[i]**2-R_t**2)**2+4*(y_1[i]**2)))/2)
        condició_2=(np.dot(v_5, vector_n))/(np.linalg.norm(v_5))
        # condició_2=(v_5[0]*vector_n[0]+ v_5[1]*vector_n[1]+v_5[2]*vector_n[2])/(np.sqrt((v_5[0]**2)+ (v_5[1]**2) +(v_5[2]**2)))
        condició_3=(np.dot(v_5, v_perp))/(np.linalg.norm(v_perp)*np.linalg.norm(v_5))
        llista_2=np.zeros(N)
        llista_k_1=np.ones(N)
        if (x_1[i]>0) and (condició_2>0):
            #Potència
            # P[i]=(2*np.cos(delta_1-gamma)*np.sin(delta_2))/(d**2)
            deca, echo, K=fa.absorcio(r, v_sc, R_t+refugi_h, y_atm, k_total)
            K=1
            llista_k_1[i]=K
            P_s[i]+=(2*K/(d**2))*np.sin(delta_2)*np.sin(delta_1+gamma)*((np.tan(theta_0)*np.cos(gamma))+np.sin(gamma))
            if P_s[i]<0:
                llista_2[i]=1

    for i in range(N-1):
        P_s[i]=P_s[i]*I_0/(l0**2)
    return P_s, llista_2, llista_k_1