from constants import l0, I, I_0, R_t, R_l, theta_0, albedo, y_atm, k_total, refugi_h, R_e, R_p
import funcions_lluna as fl
import numpy as np
import funcions_absorcio as fa
import funció_rajos_sol as frs

def funció_1(x_1, y_1, z_1, x_2, y_2, z_2, x_3, y_3, z_3, N):
    S_prima= [np.ones(3) for _ in range(N)]
    P_l=np.zeros(N)
    L=[np.ones(3) for _ in range(N)]
    comptador_3=0
    for i in range (N):
        v_sol=np.array([x_1[i], y_1[i], z_1[i]])
        v_lluna=np.array([x_2[i], y_2[i], z_2[i]])
        r=np.array([x_3, y_3, z_3])
        S_prima[i][0], S_prima[i][1], S_prima[i][2]=fl.vector_s_prima(v_sol, v_lluna, R_l)
        L[i]=fl.punt_L_1(x_1[i], y_1[i], z_1[i], x_2[i], y_2[i], z_2[i], S_prima[i][0], S_prima[i][1], S_prima[i][2], R_l)
        # dist_1= np.linalg.norm(r-L_1) + np.linalg.norm(v_sol-L_1)
        # dist_2= np.linalg.norm(r-L_2) + np.linalg.norm(v_sol-L_2)
        # b_1=True
        # if dist_1>dist_2:
        #     b_1=False
        #     L[i]=L_2
        # if b_1: L[i]=L_1
        
        d=np.sqrt(((x_1[i]-L[i][0])**2)+((y_1[i]-L[i][1])**2)+((z_1[i]-L[i][2])**2))
        cos_theta_3=(np.sqrt(((L[i][0]-x_2[i])**2)+ ((L[i][1]-y_2[i])**2)))/(np.sqrt(((L[i][0]-x_2[i])**2)+ ((L[i][1]-y_2[i])**2)+ ((L[i][2]-z_2[i])**2)))
        theta_3=np.arccos(cos_theta_3)
        cos_theta_4=(np.sqrt(((x_1[i]-x_2[i])**2)+ ((y_1[i]-y_2[i])**2)))/(np.sqrt(((x_1[i]-x_2[i])**2)+ ((y_1[i]-y_2[i])**2)+ ((z_1[i]-z_2[i])**2)))
        
        #Delta 1
        phi_1=np.arctan((y_1[i]-y_2[i])/(x_1[i]-x_2[i]))
        phi_2=np.arctan((L[i][1]-y_2[i])/(L[i][0]-x_2[i]))
        v_11=np.array([((y_1[i]-y_2[i])/np.sin(phi_1))*np.cos(phi_2), ((y_1[i]-y_2[i])/np.sin(phi_1))*np.sin(phi_2), (z_1[i]-z_2[i])])
        v_13=np.array([L[i][0]-x_2[i], L[i][1]-y_2[i], L[i][2]-z_2[i]])
        v_12=v_11-v_13
        # v_12=np.array([(y_1[i]/np.sin(phi))-x_3, 0, z_1[i]-z_3])
        # epsilon_1=np.arccos((np.dot(v_13, v_12))/(np.linalg.norm(v_13)*np.linalg.norm(v_12)))
        epsilon_1=np.arctan2(np.linalg.norm(np.cross(v_13,v_12)), np.dot(v_13, v_12))
        delta_1=(np.pi/2)-epsilon_1

        #Delta 2
        v_21=np.array([((x_1[i]-x_2[i])*(cos_theta_3/cos_theta_4)), ((y_1[i]-y_2[i])*(cos_theta_3/cos_theta_4)), 0])
        v_23=np.array([L[i][0]-x_2[i], L[i][1]-y_2[i], 0])
        v_22=v_21-v_23
        epsilon_2=np.arctan2(np.linalg.norm(np.cross(v_23, v_22)), np.dot(v_23, v_22))
        # epsilon_2=np.arccos((np.dot(v_23, v_22))/(np.linalg.norm(v_23)*np.linalg.norm(v_22)))
        delta_2=(np.pi/2)-epsilon_2

        # v_5=np.array([x_1[i]-L[i][0], y_1[i]-L[i][1], z_1[i]-L[i][2]])
        # v_6=np.array([x_1[i]-x_2[i], y_1[i]- y_2[i], z_1[i]-z_2[i]])
        # v_perp=np.array([L[i][0]-x_2[i], L[i][1]-y_2[i], L[i][2]-z_2[i]])
        # vector_n=np.array([((L[i][0]-x_2[i])*np.cos(0)+(L[i][2]-z_2[i])*np.sin(0)),0,  -(L[i][0]-x_2[i])*np.sin(0)+(L[i][2]-z_2[i])*np.cos(0)])
        # # condició_1= np.sqrt((R_l**2-(y_1[i]-y_2[i])**2-(z_1[i]-z_2[i])**2+np.sqrt(((y_1[i]-y_2[i])**2+(z_1[i]-z_2[i])**2-R_l**2)**2+4*((y_1[i]-y_2[i])**2)))/2)
        # # condició_2=(np.dot(v_5, vector_n))/(np.linalg.norm(vector_n)*np.linalg.norm(v_5))
        # condició_3=(np.dot(v_5, v_perp))/(np.linalg.norm(v_perp)*np.linalg.norm(v_5))

        llista_3=np.zeros(N)


        v_5=np.array([x_1[i]- L[i][0], y_1[i]- L[i][1], z_1[i]-L[i][2]])
        v_perp=np.array([L[i][0]-x_2[i], L[i][1]-y_2[i], L[i][2]-z_2[i]])
        # alfa=np.arccos(np.dot(v_5, v_perp)/(np.linalg.norm(v_5)*np.linalg.norm(v_perp)))
        # v_s=np.array([L[i][0], L[i][1], L[i][2]])
        # tau=np.arccos(np.dot(v_5, v_s)/(np.linalg.norm(v_s)*np.linalg.norm(v_5)))
        # condició_1= frs.mapa(alfa, tau)
        # vector_n=np.array([(np.cos(0)*v_perp[0])+(np.sin(0)*v_perp[2]),0,  -(np.sin(0)*v_perp[0])+(np.cos(0)*v_perp[2])])
        angle_perp=np.arctan2(np.linalg.norm(np.cross(v_5, v_perp)), np.dot(v_5, v_perp))
        condició_2=True
        if (angle_perp>(np.pi/2)) or (angle_perp<(-np.pi/2)):
            condició_2=False
        # condició_2=(np.dot(v_5, vector_n))/(np.linalg.norm(v_5)*np.linalg.norm(vector_n))
        q=-(v_5[0]*L[i][0]+v_5[1]*L[i][1]+v_5[2]*L[i][2])/(v_5[0]**2+(v_5[1]**2)+ (v_5[2]**2))
        D=np.linalg.norm(L[i]+q*v_5)

        # if ((x_1[i]-x_2[i])>0) and (condició_2>0) and (condició_3>0) and (not clàusula_1) and (not clàusula_2):
        # if ((x_1[i]-x_2[i])*L[i][0]>=0)and (condició_3>0):
        if (condició_2) and (D>R_t):
            #Potència
            # P[i]=(2*np.cos(delta_1-gamma)*np.sin(delta_2))/(d**2)
            P_l[i]+=(albedo/(2*np.pi*(d**2)))*((np.cos(epsilon_2))**2)*((np.sin(delta_1))**2)
            if P_l[i]<0:
                llista_3[i]=1
            comptador_3+=1
    return P_l, S_prima, L, llista_3, comptador_3

def funció_2(x_1, y_1, z_1, x_2, y_2, z_2, x_3, y_3, z_3, L, S_prima, N,gamma, P_l):
    P_l2=np.zeros(N-1)
    cos_theta_0 = np.cos(theta_0)
    comptador_4=0
    comptador_5=[0, np.zeros(N-1)]
    for i in range(N-1):
        v_sol=np.array([x_1[i], y_1[i], z_1[i]])
        v_lluna=np.array([x_2[i], y_2[i], z_2[i]])
        r=np.array([x_3, y_3, z_3])
        v_sc =np.array([-S_prima[i][0]+x_3, -S_prima[i][1]+ y_3, -S_prima[i][2]+ z_3])  # vector de s' a casa
        cos_theta_1=(np.sqrt((L[i][0]**2)+ (L[i][1]**2)))/(np.sqrt((L[i][0]**2)+ (L[i][1]**2)+ (L[i][2]**2)))
        d=np.sqrt(((L[i][0]-x_3)**2)+((L[i][1]-y_3)**2)+((L[i][2]-z_3)**2))

        #Delta 1
        phi=np.arctan(L[i][1]/L[i][0])
        v_11=np.array([(L[i][1]/np.sin(phi)), 0, L[i][2]])
        v_13=np.array([x_3, y_3, z_3])
        v_12=np.array([(L[i][1]/np.sin(phi))-x_3, 0, L[i][2]-z_3])
        epsilon_1=np.arccos((np.dot(v_13, v_12))/(np.linalg.norm(v_13)*np.linalg.norm(v_12)))
        delta_1=(np.pi/2)-epsilon_1

        #Delta 2
        v_21=np.array([(L[i][0]*(cos_theta_0/cos_theta_1)), (L[i][1]*(cos_theta_0/cos_theta_1)), 0])
        v_23=np.array([x_3, 0, 0])
        v_22=np.array([(L[i][0]*cos_theta_0/cos_theta_1-x_3),(L[i][1]*cos_theta_0/cos_theta_1),0])
        epsilon_2=np.arccos((np.dot(v_23, v_22))/(np.linalg.norm(v_23)*np.linalg.norm(v_22)))
        delta_2=(np.pi/2)-epsilon_2

        v_5=np.array([L[i][0]-x_3, L[i][1]-y_3, L[i][2]-z_3])
        v_perp=np.array([np.cos(theta_0), 0, -np.sin(theta_0)])
        vector_n=np.array([(np.cos(gamma)*v_perp[0])-(np.sin(gamma)*v_perp[2]),0,  (np.sin(gamma)*v_perp[0])+(np.cos(gamma)*v_perp[2])])
        # condició_1= np.sqrt((R_t**2-L[i][1]**2-L[i][2]**2+np.sqrt((L[i][1]**2+L[i][2]**2-R_t**2)**2+4*(L[i][1]**2)))/2)
        condició_2=(np.dot(v_5, vector_n))/(np.linalg.norm(v_5))
        # condició_3=(np.dot(v_5, v_perp))/(np.linalg.norm(v_perp)*np.linalg.norm(v_5))

        # clàusula_1, clàusula_2= fl.clausules_lluna(v_lluna,v_sol,S_prima[i],r,R_l,R_t,1000)

        v_5=np.array([L[i][0]- x_3, L[i][1]- y_3, L[i][2]-z_3])
        v_perp=np.array([np.cos(theta_0), 0, np.sin(theta_0)])
        alfa=np.arccos(np.dot(v_5, v_perp)/(np.linalg.norm(v_5)*np.linalg.norm(v_perp)))
        v_s=np.array([np.sin(theta_0), 0, -np.cos(theta_0)])
        tau=np.arccos(np.dot(v_5, v_s)/(np.linalg.norm(v_s)*np.linalg.norm(v_5)))
        condició_1= frs.mapa(alfa, tau)
        vector_n=np.array([(np.cos(gamma)*v_perp[0])+(np.sin(gamma)*v_perp[2]),0,  -(np.sin(gamma)*v_perp[0])+(np.cos(gamma)*v_perp[2])])
        condició_2=(np.dot(v_5, vector_n))/(np.linalg.norm(v_5)*np.linalg.norm(vector_n))
        

        llista_4=np.zeros(N)
        llista_k_2=np.ones(N)
        # if (L[i][0]>0) and (condició_2>0) and (condició_3>0) and (not clàusula_1) and (not clàusula_2):
        if (L[i][0]>0) and (condició_1) and (condició_2>0) and (P_l[i]!=0):
            #Potència
            # P[i]=(2*np.cos(delta_1-gamma)*np.sin(delta_2))/(d**2)
            # Q=fl.quof_fase_lluna(v_sol, v_lluna)
            deca, echo, K=fa.absorcio(r, v_sc, R_t+refugi_h, y_atm, k_total)
            # llista_k_2[i]=K
            # if (Q==0) or (K==0):
            if (K==0):
                comptador_5[0]+=1
                comptador_5[1][i]=i
            # P_l2[i]+=(P_l[i]*Q*K/(2*np.pi*(d**2)))*((np.cos(epsilon_2))**2)*((np.sin(delta_1+gamma))**2)
            P_l2[i]+=(P_l[i]*K/(2*np.pi*(d**2)))*((np.cos(epsilon_2))**2)*((np.sin(delta_1+gamma))**2)
            comptador_4+=1
            if P_l2[i]<0:
                llista_4[i]=1
    for i in range(N-1):
        P_l2[i]=P_l2[i]*I_0/(l0**4)
    return P_l2, llista_4, llista_k_2, comptador_4, comptador_5