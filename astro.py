import numpy as np
from matplotlib import pyplot as plt
from matplotlib import animation as ani
from termcolor import colored
from constants import theta_0 as refugi_lat, refugi_lon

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



# valors inicials
# Posicions respecte al Sol [m] i velocitats [m/s]
# Marc: eclíptica J2000 centrada al Sol, 2027-01-01 00:00 TDB
a  = np.array([-2.540615081997716e10,  1.448955609616525e11, -8.552689362190664e6])   # Sol -> Terra  # check
da = np.array([-2.982982044829179e4,  -5.247162356128969e3,  1.035446986291877])                      # check

b  = np.array([-2.576201731894428e10,  1.447354479216824e11,  -4.004071002810448e7])  # Sol -> Lluna  # check
db = np.array([-2.947009015813268e4,  -6.179088071034016e3,     -4.405807059599454e1])                # check

R = np.array([a, da, b, db])

m0 = np.array([-0.1850, 0.9016, -0.3909])           # centre terra -> lat=0 lon=0
theta0 = np.radians(100.66)


# normalització
l0 = 384400000
t0 = np.sqrt(l0**3/((Mt+Ms)*G))

coefB = Ml/(Ms+Mt)
coefC = (Ms+Ml)/(Ms+Mt)
coefD = Mt/(Ms+Mt)

hour = hour/t0
day  = day/t0
year = year/t0

a    = a/l0
da   = t0/l0 * da
b    = b/l0
db   = t0/l0 * db
R = np.array([a, da, b, db])

omega = omega*t0


def fa(R):
    return R[1]

def fb(R):
    return R[3]

def fda(R):
    a = R[0]
    b = R[2]
    La = np.linalg.norm(a)
    Lb = np.linalg.norm(b)
    Lab= np.linalg.norm(a-b)
    return - ( a/La**3 + coefB*( (a-b)/Lab**3 + b/Lb**3 ) )

def fdb(R):
    a = R[0]
    b = R[2]
    La = np.linalg.norm(a)
    Lb = np.linalg.norm(b)
    Lab= np.linalg.norm(a-b)
    return - ( coefC*b/Lb**3 + coefD*( (b-a)/Lab**3 + a/La**3 ) )

def F(R):
    return np.array([
        fa(R),
        fda(R),
        fb(R),
        fdb(R)
    ])

def step_RK2(R, t, F, h):
    K1 = h*F(R)
    R2 = R.copy() + K1/2
    K2 = h*F(R2)

    return R + K2

def step_RK4(R, t, F, h):
    K1 = F(R)
    R2 = R.copy() + h/2*K1
    K2 = F(R2)
    R3 = R.copy() + h/2*K2
    K3 = F(R3)
    R4 = R.copy() + h*K3
    K4 = F(R4)

    return R + h/6 * (K1 + 2*K2 + 2*K3 + K4)

def Euler(R=R, h=hour, t_final=year, F=F):
    R_hist = [R]
    for t in np.linspace(0, t_final, int(t_final/h)+1):

        R += F(R) * h

        R_hist.append(R.copy())

    return R_hist

def RK2(R=R, h=hour, t_final=year, F=F):
    R_hist = [R]
    for t in np.linspace(0, t_final, int(t_final/h)+1):

        R = step_RK2(R, t, F, h)

        R_hist.append(R.copy())

    return R_hist

def RK4(R=R, h=hour, t_final=year, F=F):
    R_hist = [R]
    for t in np.linspace(0, t_final, int(t_final/h)+1):

        R = step_RK4(R, t, F, h)

        R_hist.append(R.copy())
    
    return R_hist

def canviMarcSolTerra(R_hist, h=hour):
    t=0
    s_hist=[]
    l_hist=[]

    for R in R_hist:

        th = theta0 + omega*t
        
        s = -R[0]
        l = R[2]-R[0]

        Rx = np.array([
            [1, 0,            0           ],
            [0, np.cos(eps), -np.sin(eps)],
            [0, np.sin(eps),  np.cos(eps)],
        ])

        Rz = np.array([
            [ np.cos(th+refugi_lon), np.sin(th+refugi_lon), 0],
            [-np.sin(th+refugi_lon), np.cos(th+refugi_lon), 0],
            [ 0,          0,          1],
        ])

        s = Rz @ Rx @ s
        s_hist.append(s)

        l = Rz @ Rx @ l
        l_hist.append(l)
        
        t+=h

    return s_hist, l_hist

def comprovacions(s_hist, l_hist, R_hist, h=hour):
    s_hist = np.array(s_hist)
    l_hist = np.array(l_hist)
    R_hist = np.array(R_hist)

    ### Dies en un any
    n_dies = 0
    is_pos = s_hist[0][0] >= 0
    for a in s_hist:
        if not is_pos and a[0] >= 0:
            is_pos = True
            n_dies += 1
        elif is_pos and a[0] < 0:
            is_pos = False
    if n_dies == 365:
        print(colored("✓ En la simulació el sol surt 365 cops", "green"))
    else:
        print(colored("X En la simulació l'any no té 365 dies", "red"))


    ### Dies per cicle llunar
    durades = []
    inici_cicle = -1
    angle_sol = np.arctan2(s_hist[0][1], s_hist[0][0])
    angle_lluna=np.arctan2(l_hist[0][1], l_hist[0][0])
    angle_pos = (angle_lluna - angle_sol + np.pi) % (2*np.pi) - np.pi >= 0
    for i in range(len(s_hist)):
        prev = angle_pos
        angle_sol = np.arctan2(s_hist[i][1], s_hist[i][0])
        angle_lluna=np.arctan2(l_hist[i][1], l_hist[i][0])
        angle_pos = (angle_lluna - angle_sol + np.pi) % (2*np.pi) - np.pi >= 0
        if angle_pos and not prev:
            if inici_cicle >= 0:
                durades.append((i-inici_cicle)*h/day)
            inici_cicle = i
    mitjana = np.round(np.mean(durades), 1)
    if mitjana == 29.5:
        print(colored("✓ En la simulació els mesos sinódics duren 29.5 dies", "green"))
    else:
        print(colored(f"X En la simulació els mesos sinódics duren {mitjana} dies, haurien de durar 29.53 dies", "red"))


    ### Afeli i periheli
    afeli    = 152097701000/l0
    periheli = 147098074000/l0
    dist = np.zeros(len(s_hist))
    for i in range(len(s_hist)):
        dist[i] = np.linalg.norm(s_hist[i])
    e_afeli = np.abs(np.max(dist)-afeli)/afeli
    e_periheli = np.abs(np.min(dist)-periheli)/periheli
    if e_afeli <= 1e-6 and e_periheli <= 1e-6:
        print(colored(f"✓ Errors en afeli i periheli menors al 0.0001%, {e_afeli*100:.4g}% i {e_periheli*100:.4g}% respectivament", "green"))
    elif e_afeli <= 1e-4 and e_periheli <= 1e-4:
        print(colored(f"? Errors en afeli i periheli menors al 0.01%, {e_afeli*100:.4g}% i {e_periheli*100:.4g}% respectivament", "yellow"))
    else:
        print(colored(f"X Errors en afeli i periheli majors al 0.01%, {e_afeli*100:.4g}% i {e_periheli*100:.4g}% respectivament", "red"))

    ### Apogeu i perigeu lluna
    perigeu = 357284000/l0 #https://www.fourmilab.ch/earthview/pacalc.html
    apogeu  = 406608000/l0
    dist = np.zeros(len(l_hist))
    for i in range(len(l_hist)):
        dist[i] = np.linalg.norm(l_hist[i])
    e_apogeu = np.abs(np.max(dist)-apogeu)/apogeu
    e_perigeu = np.abs(np.min(dist)-perigeu)/perigeu
    if e_apogeu <= 1e-6 and e_perigeu <= 1e-6:
        print(colored(f"✓ Errors en apogeu i perigeu menors al 0.0001%, {e_apogeu*100:.4g}% i {e_perigeu*100:.4g}% respectivament", "green"))
    elif e_apogeu <= 1e-4 and e_perigeu <= 1e-4:
        print(colored(f"? Errors en apogeu i perigeu menors al 0.01%, {e_apogeu*100:.4g}% i {e_perigeu*100:.4g}% respectivament", "yellow"))
    else:
        print(colored(f"X Errors en apogeu i perigeu majors al 0.01%, {e_apogeu*100:.4g}% i {e_perigeu*100:.4g}% respectivament", "red"))


    ### conservacions
    Mtot = Ms + Mt + Ml
    rS, vS = [], []
    rT, vT = [], []
    rL, vL = [], []
    for R in R_hist:
        rS.append(-(Mt*R[0] + Ml*R[2]) / Mtot)
        vS.append(-(Mt*R[1] + Ml*R[3]) / Mtot)
        rT.append(R[0] + rS[-1])
        vT.append(R[1] + vS[-1])
        rL.append(R[2] + rS[-1])
        vL.append(R[3] + vS[-1])
    rS, vS, rT, vT, rL, vL = np.array(rS), np.array(vS), np.array(rT), np.array(vT), np.array(rL), np.array(vL)
    K = 1/2*(Ms*np.sum(vS**2, axis=1)+
             Mt*np.sum(vT**2, axis=1)+
             Ml*np.sum(vL**2, axis=1))
    Gn = 1/(Ms+Mt)    # G en unitats normalitzades
    U = -Gn*(Ms*Mt/np.linalg.norm(s_hist, axis=1)+
            Ms*Ml/np.linalg.norm(R_hist[:, 2], axis=1)+
            Ml*Mt/np.linalg.norm(l_hist, axis=1))
    E = K + U
    L = Ms*np.cross(rS, vS) + Mt*np.cross(rT, vT) + Ml*np.cross(rL, vL)
    dE= np.max(np.abs(E - E[0])/np.abs(E[0]))
    dL= np.max(np.abs(L - L[0])/np.abs(L[0]))
    for nom, d in (("energia", dE), ("moment angular", dL)):
        if d <= 1e-10:
            print(colored(f"✓ Deriva de {nom} menor a 1e-10 ({d:.3g})", "green"))
        elif d <= 1e-6:
            print(colored(f"? Deriva de {nom} menor a 1e-6 ({d:.3g})", "yellow"))
        else:
            print(colored(f"X Deriva de {nom} major a 1e-4 ({d:.3g})", "red"))


    ### Declinació òrbita lunar
    incli = []
    for l in l_hist:
        incli.append(np.arctan2(l[2], np.sqrt(l[0]**2+l[1]**2)))
    incli = np.round(np.max(incli)/2/np.pi*360, 1)
    if incli == 27.7:
        print(colored("✓ En la simulació la declinació de la lluna és de 27.7", "green"))
    else:
        print(colored(f"X En la simulació la declinació de la lluna és de {incli}, hauria de ser de 27.7", "red"))


    ### El sol surt per l'est?
    efectivament = True
    pos = s_hist[0][0] >= 0
    for s in s_hist:
        if s[0] >= 0 and not pos:
            if s[1] < 0:
                efectivament = False
            pos = True
        elif s[0] < 0:
            pos = False
    if efectivament:
        print(colored("✓ En la simulació el sol surt per l'est", "green"))
    else:
        print(colored("X En la simulació el sol no surt per l'est", "red"))



def meridia(t):
    th = theta0 + omega*t
    x_eq, y_eq = np.cos(th), np.sin(th)
    return np.array([x_eq,
                    y_eq*np.cos(eps),
                    -y_eq*np.sin(eps)])


        


if __name__ == "__main__":
    print("Running from main")

    H = hour

    R_hist = RK4(h=H)
    print("MN done")

    
    #comprovacions(s_hist, l_hist, R_hist, h=H)


    