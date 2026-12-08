"""
Aquest cop no s'intenta forçar per càlcul numèric que d<P>_t/d\gamma=0. En canvi, si aquest
és zero és que <sin(\delta^1(t)-gamma)>_t=0.
Així que aplicarem el mètode de la bisectriu per trobar aquest. Començarem amb un gamma
màxim i mínim al voltant de <\dalta^1(t)>_t.
"""
import numpy as np
import astro
from astro import l0

def extracció_de_dades(list, index):
    resposta=[]
    for i in list:
        resposta.append((i[index]))
    return resposta

def funció(x_1,y_1, z_1, x_3, y_3, z_3, g, N, Delta):
    suma_2=0
    for i in range(N-1):
        noméssi= np.sqrt((R_t**2-y_1[i]**2-z_1[i]**2+np.sqrt((y_1[i]**2+z_1[i]**2-R_t**2)**2+4*(y_1[i]**2)))/2)
        if ( x_1[i]>noméssi):
            phi=np.arctan(y_1[i]/x_1[i])
            v_11=np.array([(y_1[i]/np.sin(phi)), 0, z_1[i]])
            v_13=np.array([x_3, y_3, z_3])
            v_12=np.array([(y_1[i]/np.sin(phi))-x_3, 0, z_1[i]-z_3])
            epsilon_1=np.arccos((np.dot(v_13, v_12))/(np.linalg.norm(v_13)*np.linalg.norm(v_12)))
            delta_1=(np.pi/2)-epsilon_1
            suma_2+=np.sin(delta_1-g)
    return 0

fitxer=open('valor_de_gamma.csv', 'w')

#Dades
R_hist = astro.RK4()
s_hist, l_hist = astro.canviMarcSolTerra(R_hist)

theta_0=42.46477584860007*np.pi/180 #latitud
cos_theta_0=np.cos(theta_0)
R_t=6371.0084*(10**3)/l0 #Radi de la terra
I= 3.828E26 #Irradiància del sol. Potència que emet a una esfera concènctrica amb el sol
I_0= 3.828E26 #Constant de normalització.


#Comencem posant les dades de les posicions del sol per partició de temps.
x_1=extracció_de_dades(s_hist, 0)
y_1=extracció_de_dades(s_hist, 1)
z_1=extracció_de_dades(s_hist, 2)


#Posem les dades de la posició de la cabanya
x_3=R_t*np.cos(theta_0)/l0
y_3=0
z_3=R_t*np.sin(theta_0)/l0

#Altres dades: Nombre de particions:
N=len(x_1)
error=10**(-5)

#Promig de delta^1
Delta=1/(N-2)
suma=0
for i in range(N-1):
    noméssi= np.sqrt((R_t**2-y_1[i]**2-z_1[i]**2+np.sqrt((y_1[i]**2+z_1[i]**2-R_t**2)**2+4*(y_1[i]**2)))/2)
    if ( x_1[i]>noméssi):
        phi=np.arctan(y_1[i]/x_1[i])
        v_11=np.array([(y_1[i]/np.sin(phi)), 0, z_1[i]])
        v_13=np.array([x_3, y_3, z_3])
        v_12=np.array([(y_1[i]/np.sin(phi))-x_3, 0, z_1[i]-z_3])
        epsilon_1=np.arccos((np.dot(v_13, v_12))/(np.linalg.norm(v_13)*np.linalg.norm(v_12)))
        delta_1=(np.pi/2)-epsilon_1
        suma+=delta_1
promig=suma*(Delta/(N-1))

gamma_0=promig-(4*np.pi/180)
gamma_f=promig+(4*np.pi/180)

error=10**(-5)
g=(gamma_0+gamma_f)/2
E=gamma_f-gamma_0

Valor_0=funció(x_1, y_1, z_1, x_3, y_3, z_3, gamma_0, N, Delta)
Valor_f=funció(x_1, y_1, z_1, x_3, y_3, z_3, gamma_f, N, Delta)

upsilon=[True, True]

if Valor_0<=0:
    upsilon[0]=False
if Valor_f<=0:
    upsilon[1]=False

if upsilon[0] and upsilon[1]:
    E=0
    print("Tots dos punts tenen valor positiu")

if (not upsilon[0]) and (not upsilon[1]):
    E=0
    print("Tots dos punts tenen valor negatiu")


if upsilon[0]:
    while(E>error):
        new= funció(x_1, y_1, z_1, x_3, y_3, z_3, g, N, Delta)
        if new >0:
            gamma_0=g
        elif new <0:
            gamma_f=g
        elif new ==0:
            E=0
        E=E/2
    if E!=0:
        g=(gamma_0+gamma_f)/2
elif upsilon[1]:
    while(E>error):
        new= funció(x_1, y_1, z_1, x_3, y_3, z_3, g, N, Delta)
        if new <0:
            gamma_0=g
        elif new >0:
            gamma_f=g
        elif new ==0:
            E=0
        E=E/2
    if E!=0:
        g=(gamma_0+gamma_f)/2
fitxer.write(str(g*180/np.pi) +";")
fitxer.close()