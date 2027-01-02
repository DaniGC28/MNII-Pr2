from astro import meridia
import astro
import numpy as np
from matplotlib import pyplot as plt
from matplotlib import animation as ani
from constants import R_e, R_p, theta_0, hour, t0

hour = hour/t0

# Constants

G  = 6.67430e-11     
Mt = 5.9722e24       
Ml = 7.342e22          
Ms = 1.98841e30       


eps    = np.radians(23.44) # rotació de la terra sobre l'eclíptica
eix_terra = eix = np.array([0, np.sin(eps), np.cos(eps)])
omega  = 7.2921159e-5

refugi_lat = np.radians(42.48121924621716)
refugi_lon = np.radians(1.7455967387680447)

# valors inicials
# Posicions respecte al Sol [m] i velocitats [m/s]
# Marc: eclíptica J2000 centrada al Sol, 2027-01-01 00:00 TDB
a  = np.array([-2.6073e10,  1.44770e11, -8.93e6])   # Sol -> Terra
da = np.array([-2.9790e4,  -5.397e3,     0.29])

b  = np.array([-2.5930e10,  1.45100e11,  2.280e7])  # Sol -> Lluna
db = np.array([-3.0792e4,  -4.978e3,     2.79])

R = np.array([a, da, b, db])

m0 = np.array([-0.1850, 0.9016, -0.3909])           # centre terra -> lat=0 lon=0
theta0 = np.radians(100.66)

def simMarcSol(R_hist, name, h=3600, speed=3600*24, fps=10, dpi=100):

    R_hist = np.array(R_hist)

    fig = plt.figure()
    ax = fig.add_subplot(111, projection="3d")

    r_max = np.max(np.abs(R_hist[:, [0, 2]]))
    ax.set_xlim(-r_max, r_max)
    ax.set_ylim(-r_max, r_max)
    ax.set_zlim(-r_max, r_max)

    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    ax.set_zlabel("Z")

    sun   = ax.scatter([0], [0], [0], color="yellow")
    earth = ax.scatter([0], [0], [0], color="blue")
    #moon = ax.scatter([0], [0], [0], color="grey")

    L1 = 0.15 * r_max
    axis_line, = ax.plot([], [], [], color="green", lw=2)

    L2 = 0.15 * r_max
    facing_line, = ax.plot([], [], [], color="purple", lw=2)

    stride = max(1, int(round(speed/fps/h)))
    indexs = np.arange(0, len(R_hist), stride)


    def update(frame):
        R = R_hist[indexs[frame]]
        t = h*indexs[frame]

        a = R[0]
        b = R[2]

        xt = a[0]
        yt = a[1]
        zt = a[2]

        xl = b[0]
        yl = b[1]
        zl = b[2]

        earth._offsets3d = ([xt], [yt], [zt])
        #moon._offsets3d = ([xl], [yl], [zl])

        axis1 = a - L1*eix
        axis2 = a + L1*eix
        axis_line.set_data_3d([axis1[0], axis2[0]], [axis1[1], axis2[1]], [axis1[2], axis2[2]])


        m = meridia(t)

        facing1 = a
        facing2 = a + L2*m
        facing_line.set_data_3d([facing1[0], facing2[0]], [facing1[1], facing2[1]], [facing1[2], facing2[2]])

    animation = ani.FuncAnimation(fig=fig, func=update, frames=len(indexs), interval=1000/fps,
    blit=False)
    animation.save(f"multimedia/{name}.mp4", writer="ffmpeg", dpi=dpi, fps=fps)
    plt.close(fig)

def simMarcTerra(s_hist, l_hist, name, h=3600, speed=3600*24, fps=10, dpi=100, elev=25, azim=30):

    s_hist = np.array(s_hist)
    l_hist = np.array(l_hist)

    fig = plt.figure()
    ax = fig.add_subplot(111, projection="3d", computed_zorder=False)
    ax.set_box_aspect((1, 1, 1))
    ax.set_proj_type("ortho")
    ax.view_init(elev=elev, azim=azim)

    r_max = np.max(np.abs(l_hist))
    ax.set_xlim(-r_max, r_max)
    ax.set_ylim(-r_max, r_max)
    ax.set_zlim(-r_max, r_max)

    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    ax.set_zlabel("Z")

    L = 0.4 * r_max
    r = 0.25 * r_max
    

    #sun   = ax.scatter([0], [0], [0], color="yellow")
    u, v = np.mgrid[0:2*np.pi:40j, 0:np.pi:20j]
    earth  = ax.plot_surface(r*np.cos(u)*np.sin(v),
                    r*np.sin(u)*np.sin(v),
                    r*np.cos(v),
                    color="blue", alpha=0.8, linewidth=0)
    moon = ax.scatter([0], [0], [0], color="grey")
    refugi = ax.scatter([r*np.cos(refugi_lon)*np.cos(refugi_lat)], 
                        [r*np.sin(refugi_lon)*np.cos(refugi_lat)],
                        [r*np.sin(refugi_lat)], color="orange", edgecolor="k")

    axis_line, = ax.plot([], [], [], color="green", lw=2)

    sun_line, = ax.plot([], [], [], color="gold", lw=2)

    phi = np.linspace(0, 2*np.pi, 200)
    Rr = r * 1.02   # lleugerament més gran que la Terra perquè no quedi tapat

    # Equador (lat = 0): cercle al pla XY
    ax.plot(Rr*np.cos(phi), Rr*np.sin(phi), 0*phi, color="red", lw=1.5)

    # Meridià de Greenwich (lon = 0): cercle al pla XZ
    ax.plot(Rr*np.cos(phi), 0*phi, Rr*np.sin(phi), color="cyan", lw=1.5)

    stride = max(1, int(round(speed/fps/h)))
    indexs = np.arange(0, len(s_hist), stride)


    def update(frame):
        s = s_hist[indexs[frame]]
        l = l_hist[indexs[frame]]
        t = h*indexs[frame]

        xs = s[0]
        ys = s[1]
        zs = s[2]

        xl = l[0]
        yl = l[1]
        zl = l[2]

        moon._offsets3d = ([xl], [yl], [zl])

        axis1 = -L*np.array([0, 0, 1])
        axis2 = L*np.array([0, 0, 1])
        axis_line.set_data_3d([axis1[0], axis2[0]], [axis1[1], axis2[1]], [axis1[2], axis2[2]])

        sun1 = r*s/np.linalg.norm(s)
        sun2 = L*s/np.linalg.norm(s)*10
        sun_line.set_data_3d([sun1[0], sun2[0]], [sun1[1], sun2[1]], [sun1[2], sun2[2]])

    animation = ani.FuncAnimation(fig=fig, func=update, frames=len(indexs), interval=1000/fps,
    blit=False)
    animation.save(f"multimedia/{name}.mp4", writer="ffmpeg", dpi=dpi, fps=fps)
    plt.close(fig)


# Simulació del cel
def sim_cel(s_hist, l_hist, h=hour, fps=30, dpi=300):
    fig, ax = plt.subplots()
    #ax.set_theta_zero_location("S")   # tau = 0 és el sud
    #ax.set_theta_direction(-1)         # positiu cap a l'oest

    phi_prima=[]
    var_phi_prima=[]
    Delta_phi=np.radians(3.5)

    #Sud (pedraforca):
    phi_1 = -np.arccos(19.5/30); phi_2 = -np.arccos(19.5/21)
    phi_prima.append([phi_1, phi_2])
    var_phi_1=np.arctan(1200/(40E3))
    var_phi_prima.append(var_phi_1)

    #Sud-est:
    phi_3 =  np.arccos(16/18.2); phi_4 =  np.arccos(16/22.35)
    var_phi_2=np.arctan(200/(20.8E3))
    phi_prima.append([phi_3, phi_4])
    var_phi_prima.append(var_phi_2)

    #Est:
    phi_5=np.arccos(8.5/28.88)-Delta_phi
    phi_6=np.arccos(8.5/28.88) +Delta_phi
    var_phi_3=np.arctan(440/(28.8E3))
    phi_prima.append([phi_5, phi_6])
    var_phi_prima.append(var_phi_3)

    # #Sud-oest:
    # phi_7=-np.arccos(19.5/40)-Delta_phi
    # phi_8=-np.arccos(19.5/40) +Delta_phi
    # var_phi_4=-np.arctan(1200/(40E3))
    # phi_prima.append(phi_7); phi_prima.append(phi_8)
    # var_phi_prima.append(var_phi_4)

    # Oest:
    phi_9=np.arccos(5.2/5.5)-Delta_phi- (np.pi/2)
    phi_10=np.arccos(5.2/5.5) +Delta_phi- (np.pi/2)
    var_phi_5=np.arctan(500/(5.5E3))
    phi_prima.append([phi_9, phi_10])
    var_phi_prima.append(var_phi_5)

    for i in range(len(var_phi_prima)):
        a, b = np.degrees(phi_prima[i][0]), np.degrees(phi_prima[i][1])
        altura = np.degrees(var_phi_prima[i])
        eix_x = np.linspace(a, b, 100)
        plt.plot(eix_x, altura*np.ones(len(eix_x)), color="red", linestyle="--")
        plt.vlines(a, 0, altura, color="red", linestyle="--")
        plt.vlines(b, 0, altura, color="red", linestyle="--")


    x_3=R_e / np.sqrt(1 + R_p**2/R_e**2 * np.tan(theta_0)**2) 
    y_3=0
    z_3=R_p**2/R_e**2 * x_3 * np.tan(theta_0)

    cabana_sol = np.array(s_hist)-np.array([x_3, 0, z_3])
    v_perp = np.array([np.cos(theta_0), 0, np.sin(theta_0)])
    v_s    = np.array([np.sin(theta_0), 0, -np.cos(theta_0)])  # sud
    v_e    = np.array([0, 1, 0])  

    altura_sol = np.pi/2 - np.arccos(np.dot(cabana_sol, v_perp)/(np.linalg.norm(cabana_sol, axis=1)*np.linalg.norm(v_perp)))
    pos_sol    = np.arctan2(np.dot(cabana_sol, v_e), np.dot(cabana_sol, v_s))

    n = int(round(24*hour / h))              # mostres per dia
    n_dies = (len(altura_sol) - 1) // n
    dies = []
    moms = np.int64(np.round(np.linspace(0, len(altura_sol), 365)))
    for i in range(n_dies):
        dies.append([np.degrees(pos_sol[i*n:(i+1)*n]), np.degrees(altura_sol[i*n:(i+1)*n])])

    trajectoria, = plt.plot(dies[0][0], dies[0][1], label="Dia 0", color="orange")
    def update(frame):
        trajectoria.set_data(dies[frame][0], dies[frame][1])
        h_sol = 0
        for altura in dies[frame][1]:
            if altura > 0:
                h_sol += h*t0/3600
        trajectoria.set_label(f"Dia: {frame}\nHores de sol: {h_sol:.2f}")
        plt.legend(loc="best")

    ax.set_ylim(0, 90)
    ax.set_xlim(-180, 180)
    ax.set_xlabel("º Respecte el Sud")
    ax.set_ylabel("º Respecte l'horitzó")
    animation = ani.FuncAnimation(fig=fig, func=update, frames=len(dies), interval=1000/fps,
        blit=False)
    animation.save("multimedia/cel.mp4", writer="ffmpeg", dpi=dpi, fps=30)
    plt.show()


if __name__ == "__main__":
    H = hour/6

    R_hist = astro.RK4(h=H)
    s_hist, l_hist = astro.canviMarcSolTerra(R_hist, h=H)

    sim_cel(s_hist, l_hist, h=H)