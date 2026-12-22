import numpy as np
import astro
from constants import l0, t0, R_e, R_p, theta_0
import funció_rajos_sol as frs

def extracció_de_dades(list, index):
    resposta=[]
    for i in list:
        resposta.append((i[index]))
    return resposta


def funció(x_1,y_1,z_1, x_3, y_3, z_3, cos_theta_0, R_t, I_0, g, N):
    dP=np.zeros(N-1)
    d2P=np.zeros(N-1)
    for i in range(N-1):
        # noméssi= np.sqrt((R_t**2-y_1[i]**2-z_1[i]**2+np.sqrt((y_1[i]**2+z_1[i]**2-R_t**2)**2+4*(y_1[i]**2)))/2)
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


        v_5=np.array([x_1[i]- x_3, y_1[i]- y_3, z_1[i]-z_3])
        v_perp=np.array([np.cos(theta_0), 0, np.sin(theta_0)])
        alfa=np.arccos(np.dot(v_5, v_perp)/(np.linalg.norm(v_5)*np.linalg.norm(v_perp)))
        v_s=np.array([np.sin(theta_0), 0, -np.cos(theta_0)])
        tau=np.arccos(np.dot(v_5, v_s)/(np.linalg.norm(v_s)*np.linalg.norm(v_5)))
        condició_1= frs.mapa(alfa, tau)
        vector_n=np.array([(np.cos(g)*v_perp[0])+(np.sin(g)*v_perp[2]),0,  -(np.sin(g)*v_perp[0])+(np.cos(g)*v_perp[2])])
        condició_2=(np.dot(v_5, vector_n))/(np.linalg.norm(v_5)*np.linalg.norm(vector_n))
        
        
        if (x_1[i]>0) and (condició_1) and (condició_2>0):
            #Potència
            dP[i]=((np.cos(epsilon_2))**2)*np.cos(delta_1+g)*np.sin(delta_1+g)/(np.pi*(d**2))

            d2P[i]= (1/(d**2))*((np.cos(epsilon_2))**2)*(np.cos(2*(delta_1+g)))
        # d2P[i]=-2*np.cos(delta_1-g)*np.sin(delta_2)/(d**2)
        
    for p in range(N-1):
        dP[p]= dP[p]*I_0/(l0**2)
        d2P[p]=d2P[p]*I_0/(l0**2)
    return dP, d2P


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
x_3=R_e / np.sqrt(1 + R_p**2/R_e**2 * np.tan(theta_0)**2) 
y_3=0
z_3=R_p**2/R_e**2 * x_3 * np.tan(theta_0)


#Altres dades: Nombre de particions:
N=len(x_1)
error=10**(-5)
gamma_0=0
gamma_f=89*np.pi/180
g=(gamma_0+gamma_f)/2
E=1
Delta=1/(N-2)


Valor_0, Derivada_0=funció(x_1,y_1,z_1, x_3, y_3, z_3, cos_theta_0, R_t, I_0, gamma_0, N)
Valor_f, Derivada_f=funció(x_1,y_1,z_1, x_3, y_3, z_3, cos_theta_0, R_t, I_0, gamma_f, N)

upsilon=[True, True, False]


suma_1, suma_2=0, 0
for p in range(N-1):
    if Derivada_0[p]<0:
        suma_1+=Valor_0[p]
    if Derivada_f[p]<0:
        suma_2+=Valor_f[p]
promig_1=suma_1*Delta/(N-1)
promig_2=suma_2*Delta/(N-1)

if promig_1<0:
    upsilon[0]=False
elif promig_1==0:
    upsilon[0]=False
    upsilon[2]=True
    E=0
    g=gamma_0
    print("cas especial 1")

if promig_2<0:
    upsilon[1]=False
elif promig_2==0:
    upsilon[1]=False
    upsilon[2]=True
    E=0
    g=gamma_f
    print("cas especial 2")

if upsilon[0] and upsilon[1] and (not upsilon[2]):
    E=0
    print("Tots dos punts tenen valor positiu")

if (not upsilon[0]) and (not upsilon[1]) and (not upsilon[2]):
    E=0
    print("Tots dos punts tenen valor negatiu")

#Llistes per a resultats:
# P=np.ones(N-1) #llista de potències que rep una placa al llarg de totes les particions de temps.
iteració=0
b1=2
if upsilon[0]:
    while(E>error):
        bravo_3, Derivada_3=funció(x_1,y_1,z_1, x_3, y_3, z_3, cos_theta_0, R_t, I_0, g, N)
        suma_3=0
        for i in range(N-1):
            if Derivada_3[i]<0:
                suma_3+=bravo_3[i]
        promig_3=suma_3*Delta/(N-1)
        if promig_3>0:
            gamma_0=g
            g=(gamma_0+gamma_f)/2
        elif(promig_3<0):
            gamma_f=g
            g=(gamma_0+gamma_f)/2
        elif(promig_3==0):
            E=0
            print("Cas especial_4")
        E=E/2
        iteració+=1
    b1=1 #bit
elif (upsilon[1]):
    while(E>error):
        bravo_4, Derivada_4=funció(x_1,y_1,z_1, x_3, y_3, z_3, cos_theta_0, R_t, I_0, g, N)

        suma_4=0
        for i in range(N-1):
            if Derivada_4[i]<0:
                suma_4+=bravo_4[i]
        promig_4=suma_4*Delta/(N-1)
        if promig_4>0:
            gamma_0=g
            g=(gamma_0+gamma_f)/2
        elif(promig_4<0):
            gamma_f=g
            g=(gamma_0+gamma_f)/2
        elif(promig_4==0):
            E=0
            print("Cas especial 4")
        E=E/2
        iteració+=1
    b1=0
f, df =funció(x_1,y_1,z_1, x_3, y_3, z_3, cos_theta_0, R_t, I_0, g, N)
comptador=0
for i in f:
    if i!=0:
        comptador+=1
fitxer.write(str(g*180/np.pi) +";"+ str(iteració) + ";" + str(b1)+ ";" + str(comptador) + ";")
fitxer.close()