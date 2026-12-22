import numpy as np
import astro
from astro import t0, l0
from constants import theta_0, I, I_0, t0, R_t, R_e, R_p, refugi_h
import funció_rajos_sol as frs

def extracció_de_dades(list, index):
    resposta=[]
    for i in list:
        resposta.append((i[index]))
    return resposta



g=np.genfromtxt('valor_de_gamma.csv', delimiter=';', filling_values=np.nan)
fitxer =open("Resultats_rajos_sol.csv", 'w')
R_hist = astro.RK4()
s_hist, l_hist = astro.canviMarcSolTerra(R_hist)

#Dades:
# theta_0=42.46477584860007*np.pi/180 #latitud
# cos_theta_0=np.cos(theta_0)
# R_t=6371.0084*(10**3)/l0 #Radi de la terra normalitzat
# I= 3.828E26 #Irradiància del sol. Potència que emet a una esfera concènctrica amb el sol
# I_0= 3.828E26 #Constant de normalització.
gamma=g[0]*np.pi/180
# gamma=10*np.pi/180

#Comencem posant les dades de les posicions del sol per partició de temps.
x_1=extracció_de_dades(s_hist, 0)
y_1=extracció_de_dades(s_hist, 1)
z_1=extracció_de_dades(s_hist, 2)

# #Comencem posant les dades de les posicions de la lluna per partició de temps
# x_2=[]
# y_2=[]
# z_2=[]

#Posem les dades de la posició de la cabanya, el segon terme sumat és la alçada respecte el nivell del mar
x_3=R_e / np.sqrt(1 + R_p**2/R_e**2 * np.tan(theta_0)**2) 
y_3=0
z_3=R_p**2/R_e**2 * x_3 * np.tan(theta_0)
x_3 += refugi_h * np.cos(theta_0)
z_3 += refugi_h * np.sin(theta_0)

#Altres dades: Nombre de particions:
N=len(x_1)

#Llistes per a resultats:
P=np.zeros(N-1) #llista de potències que rep una placa al llarg de totes les particions de temps.

# for i in range(N-1):
#     cos_theta_1=(np.sqrt((x_1[i]**2)+ (y_1[i]**2)))/(np.sqrt((x_1[i]**2)+ (y_1[i]**2)+ (z_1[i]**2)))
#     d=np.sqrt(((x_1[i]-x_3)**2)+((y_1[i]-y_3)**2)+((z_1[i]-z_3)**2))

#     #Delta 1
#     phi=np.arctan(y_1[i]/x_1[i])
#     v_11=np.array([(y_1[i]/np.sin(phi)), 0, z_1[i]])
#     v_13=np.array([x_3, y_3, z_3])
#     v_12=np.array([(y_1[i]/np.sin(phi))-x_3, 0, z_1[i]-z_3])
#     epsilon_1=np.arccos((np.dot(v_13, v_12))/(np.linalg.norm(v_13)*np.linalg.norm(v_12)))
#     delta_1=(np.pi/2)-epsilon_1

#     #Delta 2
#     v_21=np.array([(x_1[i]*(np.cos(theta_0)/cos_theta_1)), (y_1[i]*(np.cos(theta_0)/cos_theta_1)), 0])
#     v_23=np.array([(R_t*np.cos(theta_0)), 0, 0])
#     v_22=np.array([(x_1[i]*np.cos(theta_0)/cos_theta_1-x_3),(y_1[i]*np.cos(theta_0)/cos_theta_1),0])
#     epsilon_2=np.arccos((np.dot(v_23, v_22))/(np.linalg.norm(v_23)*np.linalg.norm(v_22)))
#     delta_2=(np.pi/2)-epsilon_2

#     v_5=np.array([x_1[i]-x_3, y_1[i]-y_3, z_1[i]-z_3])
#     v_perp=np.array([x_3, 0, z_3])
#     vector_n=np.array([(x_3*np.cos(gamma)+z_3*np.sin(gamma)),0,  -  x_3*np.sin(gamma)+z_3*np.cos(gamma)])
#     condició_1= np.sqrt((R_t**2-y_1[i]**2-z_1[i]**2+np.sqrt((y_1[i]**2+z_1[i]**2-R_t**2)**2+4*(y_1[i]**2)))/2)
#     condició_2=(np.dot(v_5, vector_n))/(np.linalg.norm(vector_n)*np.linalg.norm(v_5))
#     condició_3=(np.dot(v_5, v_perp))/(np.linalg.norm(v_perp)*np.linalg.norm(v_5))
    
#     if (x_1[i]>condició_1) and (condició_2>0) and (condició_3>0):
#         #Potència
#         # P[i]=(2*np.cos(delta_1-gamma)*np.sin(delta_2))/(d**2)
#         P[i]=(2/(d**2))*np.sin(delta_2)*np.sin(delta_1+gamma)*((np.tan(theta_0)*np.cos(gamma))+np.sin(gamma))
# for p in P:
#     # p=p*I_0/(l0**2)
#     fitxer.write(str(p) + ';')


P, deca, echo, comptador=frs.rajos_sol(x_1, y_1, z_1, x_3, y_3, z_3, gamma, N)


print(comptador/N, comptador, N)
# np.savetxt("Resultats_rajos_sol.csv", P.reshape(1, -1), delimiter=";")
np.savetxt("Resultats_rajos_sol.csv", P, delimiter=";")