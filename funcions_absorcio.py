import numpy as np

# Fonts d'informació (Wikipèdia)
# Llei de Beer-Lambert, Expressió per l'absorció de l'atmòsfera:
# https://es.wikipedia.org/wiki/Ley_de_Beer-Lambert#Ley_de_Beer-Lambert_en_la_atm%C3%B3sfera
# Massa de l'aire i els tres mètodes per extreure aquesta:
# https://es.wikipedia.org/wiki/Masa_de_aire_(astronom%C3%ADa)

# Llei de Beer-Lambert: I=I_0*exp(-m*k_total)
# La funció d'absorció et dona exp(-m*total)
# Llavors, per aplicar-la, és simplement: I=I_0*absorcio(...)

def absorcio(v_terra_casa,v_raig,R_t,y_atm,k_total):    # v_raig pot ser v_sol_casa o v_s_prima_casa
    # Extracció angle z:
    cos_z = np.dot(v_terra_casa,np.negative(v_raig))/(np.linalg.norm(v_terra_casa)*np.linalg.norm(v_raig))
    # Capa esfèrica amb y_atm eficaç:
    m_3 = np.sqrt(((R_t/y_atm)*cos_z)**2 + 2*(R_t/y_atm) + 1) - (R_t/y_atm)*cos_z
    # print(m_3,k_total,m_3*k_total)
    absorcio_final = np.exp(-m_3*k_total)
    return 1,1,absorcio_final   # els dos primers 1 són "placeholders" fins que ho canviem tot en els altres codis

# Angle z:

    # u = v_terra_casa
    # w = [0,0,0]
    # for i in range(3):
    #     w[i] = -v_raig[i]
    # w = np.array(w)
    # norm_u = np.linalg.norm(u)
    # norm_w = np.linalg.norm(w)
    # prod_uw = np.dot(u,w)
    # z = np.arccos(prod_uw/(norm_u*norm_w))

# funció abans d'optimitzar:

# def absorcio(v_terra_casa,v_raig,R_t,y_atm,k_total):    # v_raig pot ser v_sol_casa o v_s_prima_casa
#     # Extracció angle z:
#     u = v_terra_casa
#     w = [0,0,0]
#     for i in range(3):
#         w[i] = -v_raig[i]
#     w = np.array(w)
#     norm_u = np.linalg.norm(u)
#     norm_w = np.linalg.norm(w)
#     prod_uw = np.dot(u,w)
#     z = np.arccos(prod_uw/(norm_u*norm_w))

#     # 1) A 1r ordre, m = 1/cos(z):
#     if np.cos(z) != 0:
#         m_1 = 1/(np.cos(z))
#     else:
#         m_1 = 0
#         print("cos(z) = 0")
#     absorcio_1 = np.exp(-m_1*k_total)

#     absorcio_2=0
#     # 2) Millora del model a 1r ordre Kasten i Young:
#     # m_2 = 1/(np.cos(z) + 0.50572*(96.07995 - np.rad2deg(z))**(-1.6364))
#     # absorbcio_2 = np.exp(-m_2*k_total)

#     # 3) Capa esfèrica amb y_atm eficaç
#     quof = R_t/y_atm
#     m_3 = np.sqrt((quof*np.cos(z))**2 + 2*quof + 1) - quof*np.cos(z)
#     absorcio_3 = np.exp(-m_3*k_total)
#     return absorcio_1, absorcio_2, absorcio_3