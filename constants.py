import numpy as np

### Totes les dades amb # check han estat trobades a ssd.jpl.nasa.gov
# Constants

G  = 6.67430e-11     # check   
Mt = 5.97217e24      # check
Ml = 7.342e22       
Ms = 1.98841e30       

hour = 3600
day  = hour*24
year = day*365

eps    = np.radians(23.44)
eix_terra = eix = np.array([0, np.sin(eps), np.cos(eps)])
omega  = 7.2921159e-5

l0 = 384400000 # normalització
t0 = np.sqrt(l0**3/((Mt+Ms)*G))
R_t=6371.0084*(10**3)/l0 #Radi de la terra normalitzat

altitud_casa = 2125/l0

R_e=6378.137*(10**3)/l0  #Radi al equador
R_p=6356.752*(10**3)/l0  #Radi als pols
I= 3.828E26 #Irradiància del sol. Potència que emet a una esfera concènctrica amb el sol
I_0= 3.828E26 #Constant de normalització.
R_l=(1738.1+1736.0)*1000/(2*l0)
theta_0=np.radians(42.46477584860007) #latitud
refugi_lon = np.radians(1.7455967387680447)#longitud
refugi_h = 2220/l0
albedo=0.11
R_casa = np.sqrt(1 + np.tan(theta_0)**2) / np.sqrt((1/R_e)**2 + (np.tan(theta_0)/R_p)**2)

# Constants rellevants per definir l'absorció atmosfèrica:

y_atm = 7*1000/l0       # Altura de l'atmòsfera efectiva respecte l'altura de la casa respecte el nivell del mar

lambda_mitja_solar = 550E-9 # en metres (no normalitzeu amb l0, ja que no cal per calcular les k efectives)

# Coeficients d'extinció lineal (en metres^-1) (es normalitza després en calcular k_total)
beta_a = 12.5E-6            # Aerosols (fons net) 
beta_g = 0                  # CO2 i O2
beta_NO2 = 0.15E-6          # Diòxid de nitrògen
beta_w = 0.01E-6            # Vapor d'aigua
beta_O3 = 0.34E-6           # Ozó
beta_r = 9.7E-6             # Factor per dispersió "per Rayleigh"
beta_total = beta_a + beta_g + beta_NO2 + beta_O3 + beta_r + beta_w

k_total = beta_total*y_atm*l0       # coeficient d'extinció efectiva per l'atmòsfera
k_total = 0     # Estic arreglant això. Poso = 0 perquè l'absorció no conti res per ara.
# Fonts d'informació de tot això en PDF corresponent.