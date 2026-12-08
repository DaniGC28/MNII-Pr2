import numpy as np
import astro
from astro import t0, l0

def extracció_de_dades(list, index):
    resposta=[]
    for i in list:
        resposta.append((i[index]))
    return resposta


def funció(x_1,y_1,z_1, x_3, y_3, z_3, cos_theta_0, R_t, I_0, g, N, Delta):
    P=np.zeros(N-1)
    for i in range(N-1):
        noméssi= np.sqrt((R_t**2-y_1[i]**2-z_1[i]**2+np.sqrt((y_1[i]**2+z_1[i]**2-R_t**2)**2+4*(y_1[i]**2)))/2)
        if (x_1[i]>noméssi):
            cos_theta_1=(np.sqrt((x_1[i]**2)+ (y_1[i]**2)))/(np.sqrt((x_1[i]**2)+ (y_1[i]**2)+ (z_1[i]**2)))
            d=np.sqrt(((x_1[i]-x_3)**2)+((y_1[i]-y_3)**2)+((z_1[i]-z_3)**2))

            #Delta 1
            phi=np.arctan(y_1[i]/x_1[i])
            v_11=np.array([(y_1[i]/np.sin(phi)), 0, z_1[i]])
            v_13=np.array([x_3, y_3, z_3])
            v_12=np.array([(y_1[i]/np.sin(phi))-x_3, 0, z_1[i]-z_3])
            epsilon_1=np.arccos((np.dot(v_13, v_12))/(np.linalg.norm(v_13)*np.linalg.norm(v_12)))
            delta_1=(np.pi/2)-epsilon_1

            #Delta 2
            v_21=np.array([(x_1[i]*(cos_theta_0/cos_theta_1)), (y_1[i]*(cos_theta_0/cos_theta_1)), 0])
            v_23=np.array([(R_t*cos_theta_0), 0, 0])
            v_22=np.array([(x_1[i]*cos_theta_0/cos_theta_1-x_3),(y_1[i]*cos_theta_0/cos_theta_1),0])
            epsilon_2=np.arccos((np.dot(v_23, v_22))/(np.linalg.norm(v_23)*np.linalg.norm(v_22)))
            delta_2=(np.pi/2)-epsilon_2

            condició_2=np.cos(delta_1-g)
            if condició_2>0:
                #Potència
                P[i]=(2*np.sin(delta_1-g)*np.sin(delta_2))/(d**2)
    suma =0
    for p in P:
        suma+=p
    promig=suma*Delta*l0**2/((N-1)*I_0)
    return promig


fitxer=open('valor_de_gamma.csv', 'w')
R_hist = astro.RK4()
s_hist, l_hist = astro.canviMarcSolTerra(R_hist)

fitxer=open('valor_de_gamma.csv', 'w')


#Dades:
theta_0=42.46477584860007*np.pi/180 #latitud
cos_theta_0=np.cos(theta_0)
R_t=6371.0084*(10**3)/l0 #Radi de la terra
I= 3.828E26 #Irradiància del sol. Potència que emet a una esfera concènctrica amb el sol
I_0= 3.828E26 #Constant de normalització.


#Comencem posant les dades de les posicions del sol per partició de temps.
x_1=extracció_de_dades(s_hist, 0)
y_1=extracció_de_dades(s_hist, 1)
z_1=extracció_de_dades(s_hist, 2)

# #Comencem posant les dades de les posicions de la lluna per partició de temps
# x_2=[]
# y_2=[]
# z_2=[]

#Posem les dades de la posició de la cabanya
x_3=R_t*np.cos(theta_0)/l0
y_3=0
z_3=R_t*np.sin(theta_0)/l0

#Altres dades: Nombre de particions:
N=len(x_1)
error=10**(-5)
gamma_0=0
gamma_f=89*np.pi/180
g=(gamma_0+gamma_f)/2
E=1
Delta=1/(N-2)


Valor_0=funció(x_1,y_1,z_1, x_3, y_3, z_3, cos_theta_0, R_t, I_0, gamma_0, N, Delta)
Valor_f=funció(x_1,y_1,z_1, x_3, y_3, z_3, cos_theta_0, R_t, I_0, gamma_f, N, Delta)

upsilon=[True, True, False]


if Valor_0<0:
    upsilon[0]=False
elif Valor_0==0:
    upsilon[0]=False
    upsilon[2]=True
    E=0
    g=gamma_0

if Valor_f<0:
    upsilon[1]=False
elif Valor_f==0:
    upsilon[1]=False
    upsilon[2]=True
    E=0
    g=gamma_f

if upsilon[0] and upsilon[1] and (not upsilon[2]):
    E=0
    print("Tots dos punts tenen valor positiu")

if (not upsilon[0]) and (not upsilon[1]) and (not upsilon[2]):
    E=0
    print("Tots dos punts tenen valor negatiu")


#Llistes per a resultats:
P=np.ones(N-1) #llista de potències que rep una placa al llarg de totes les particions de temps.
if upsilon[0]:
    while(E>error):
        bravo_1=funció(x_1,y_1,z_1, x_3, y_3, z_3, cos_theta_0, R_t, I_0, g, N, Delta)
        if bravo_1<0:
            gamma_0=g
            g=(gamma_0+gamma_f)/2
        elif(bravo_1>0):
            gamma_f=g
            g=(gamma_0+gamma_f)/2
        elif(bravo_1==0):
            E=0
        E=E/2
elif (upsilon[1]):
    while(E>error):
        bravo_2=funció(x_1,y_1,z_1, x_3, y_3, z_3, cos_theta_0, R_t, I_0, g, N, Delta)
        if bravo_2>0:
            gamma_0=g
            g=(gamma_0+gamma_f)/2
        elif(bravo_2<0):
            gamma_f=g
            g=(gamma_0+gamma_f)/2
        elif(bravo_2==0):
            E=0
        E=E/2
fitxer.write(str(g*180/np.pi) +";")
fitxer.close()