from astro import l0, t0
import numpy as np

l0 = l0
t0= t0
R_t=6371.0084*(10**3)/l0 #Radi de la terra normalitzat
I= 3.828E26 #Irradiància del sol. Potència que emet a una esfera concènctrica amb el sol
I_0= 3.828E26 #Constant de normalització.
R_l=(1738.1+1736.0)*1000/(2*l0)
theta_0=42.46477584860007*np.pi/180 #latitud
albedo=0.11