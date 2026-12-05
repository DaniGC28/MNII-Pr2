import numpy as np
import astro

def extracció_de_dades(list, index):
    resposta=[]
    for i in list:
        resposta.append(i[index])
    return resposta


#Fitxer de resultats
fitxer=open("Resulats_rajos_sol.csv", 'w')
g=np.genfromtxt('valor_de_gamma.csv')

R_hist = astro.RK4()
s_hist, l_hist = astro.canviMarcSolTerra(R_hist)

#Dades:
theta_0=42.46477584860007*np.pi/180 #latitud
cos_theta_0=np.cos(theta_0)
R_t=6371.0084*(10**3) #Radi de la terra
I= 3.828E26 #Irradiància del sol. Potència que emet a una esfera concènctrica amb el sol
# gamma=g[0:0]
gamma=10*np.pi/180

#Comencem posant les dades de les posicions del sol per partició de temps.
x_1=extracció_de_dades(s_hist, 0)
y_1=extracció_de_dades(s_hist, 1)
z_1=extracció_de_dades(s_hist, 2)
#Posem les dades de la posició de la cabanya
x_3=R_t*np.cos(theta_0)
y_3=0
z_3=R_t*np.sin(theta_0)

comptador_1=0
comptador_2=0
comptador_3=0
N=len(x_1)
for i in range(N-1):
    noméssi= np.sqrt((R_t**2-y_1[i]**2-z_1[i]**2+np.sqrt((y_1[i]**2+z_1[i]**2-R_t**2)**2+4*(y_1[i]**2)))/2)
    if (x_1[i]>noméssi):
        comptador_1+=1
    if (x_1[i]>0):
        comptador_2+=1
    if (x_1[i]>x_3):
        comptador_3+=1

print(comptador_1)
print(comptador_2)
print("Nombre de iteracions:", N)
print("Casos on x_1>x_3:", comptador_3)