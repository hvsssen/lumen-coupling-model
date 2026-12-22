# VERSION EN UNITES REELLES : longueur = µm, temps = minute, pression = Pa
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt

# ==== Bloc 1 : les parametres ====

C12 = 8e-4       # µm^2/(min*Pa)  conductivite du pont entre les lumens 1 et 2
C23 = 8e-4       # conductivite du pont entre les lumens 2 et 3
C13 = 8e-4       # pont entre 1 et 3 (0 = chaine, 8e-4 = triangle)
gamma1 = 1000.0  # Pa*µm  tension de la paroi du lumen 1
gamma2 = 1000.0  # Pa*µm  tension de la paroi du lumen 2
gamma3 = 1000.0  # Pa*µm  tension de la paroi du lumen 3
gammaC = 1000.0  # Pa*µm  tension de la jonction cellule-cellule
R1_0 = 3.0       # µm  rayon initial du lumen 1
R2_0 = 4.0       # µm  rayon initial du lumen 2
R3_0 = 5.0       # µm  rayon initial du lumen 3
t_max = 1500.0   # min  duree de la simulation

Lv = 2e-5         # µm/(min*Pa)  permeabilite de la paroi a l'eau
c0 = 7.7e5         # Pa  concentration en solute a l'exterieur (300 mOsm * R * T)

# ==== Bloc 2 : la geometrie ====

theta1 = np.arccos(gammaC / (2 * gamma1))
theta2 = np.arccos(gammaC / (2 * gamma2))
theta3 = np.arccos(gammaC / (2 * gamma3))

g1 = 2 * theta1 - np.sin(2 * theta1)
g2 = 2 * theta2 - np.sin(2 * theta2)
g3 = 2 * theta3 - np.sin(2 * theta3)

def aire(R, g):
    return g * R**2

def perimetre(R, theta):
    return 4 * theta * R

p = 2000.0      # Pa*µm/min  pompe a solute (0 = pas de pompe)


# ==== Bloc 3 : les conditions initiales ====

A1_0 = aire(R1_0, g1)
A2_0 = aire(R2_0, g2)
A3_0 = aire(R3_0, g3)

# chaque lumen part de lequilibe pour l'eau : c - c0 = gamma/R , avec c = N/A
N1_0 = A1_0 * (c0 + gamma1 / R1_0)
N2_0 = A2_0 * (c0 + gamma2 / R2_0)
N3_0 = A3_0 * (c0 + gamma3 / R3_0)  

y0 = [R1_0, R2_0, R3_0, N1_0, N2_0, N3_0]



""" Laplace pousse l'eau dehors, 
  l'osmose la fait entrer, 
   les tubes la déplacent.
 Ce que l'un perd, l'autre le gagne."""

# ==== Bloc 4 : les equations differentielles ====
def equations(t, y):
    R1, R2, R3, N1, N2, N3 = y

    A1, A2, A3 = aire(R1, g1), aire(R2, g2), aire(R3, g3)
    c1, c2, c3 = N1 / A1, N2 / A2, N3 / A3
    P1, P2, P3 = gamma1 / R1, gamma2 / R2, gamma3 / R3     # Laplace

    # ecoulement dans les tubes (J12 > 0 : de 1 vers 2)
    J12 = C12 * (P1 - P2)
    J23 = C23 * (P2 - P3)
    J13 = C13 * (P1 - P3)
    c_amont12 = c1 if J12 > 0 else c2
    c_amont23 = c2 if J23 > 0 else c3
    c_amont13 = c1 if J13 > 0 else c3

    # eau qui entre par la paroi (osmose contre Laplace)
    eau_paroi1 = Lv * perimetre(R1, theta1) * ((c1 - c0) - gamma1 / R1)
    eau_paroi2 = Lv * perimetre(R2, theta2) * ((c2 - c0) - gamma2 / R2)
    eau_paroi3 = Lv * perimetre(R3, theta3) * ((c3 - c0) - gamma3 / R3)

    # eau : la paroi, puis ce qui part (-) et ce qui arrive (+) par les tubes
    dA1_dt = eau_paroi1 - J12 - J13
    dA2_dt = eau_paroi2 + J12 - J23
    dA3_dt = eau_paroi3 + J23 + J13

    # solute : la pompe, puis les tubes
    dN1_dt =   p * perimetre(R1, theta1) - J12 * c_amont12 - J13 * c_amont13
    dN2_dt = p * perimetre(R2, theta2) + J12 * c_amont12 - J23 * c_amont23
    dN3_dt = p * perimetre(R3, theta3) + J23 * c_amont23 + J13 * c_amont13

    dR1_dt = dA1_dt / (2 * g1 * R1)
    dR2_dt = dA2_dt / (2 * g2 * R2)
    dR3_dt = dA3_dt / (2 * g3 * R3)
    return [dR1_dt, dR2_dt, dR3_dt, dN1_dt, dN2_dt, dN3_dt]


# ==== Bloc 5 : la resolution jusqu'a un seul gagnant ====
morts = []                          # lumens disparus : 0, 1 ou 2

def equations_suite(t, y):
    d = equations(t, y)
    for i in morts:
        d[i], d[i + 3] = 0, 0       # un lumen disparu ne bouge plus
    return d

def lumen_vide(t, y):
    return min(y[i] for i in range(3) if i not in morts) - 1e-3
lumen_vide.terminal = True

temps, valeurs = [], []                 # les morceaux de solution, mis bout a bout
def lancer(equations, y0, t_debut, t_max):
    global C12, C23, C13
    sol = solve_ivp(equations_suite, (t_debut, t_max), y0, events=lumen_vide, max_step=0.5)
    temps.append(sol.t)                 # on sauve ce morceau
    valeurs.append(sol.y)
    if sol.t_events[0].size > 0:
        t_ev = sol.t_events[0][0]
        print(f"Un lumen se vide a t = {t_ev:.1f} min")
        # on enleve le lumen vide
        for i in range(3):
            if i not in morts and sol.y[i, -1] < 2e-3:
                morts.append(i)
                break
        if morts[-1] == 0: C12, C13 = 0, 0    # lumen 1 mort on coupe ses tubes
        elif morts[-1] == 1:
            # lumen 2 mort (celui du milieu) : il devient un tuyau
            lien = C12 * C23 / (C12 + C23)       # ses 2 tubes l'un apres l'autre (serie) : 1/lien = 1/C12 + 1/C23
            if C13 == 0:                         # chaine : 1 et 3 n'etaient pas relies
                C13 = lien
            else:                                # triangle : 1 et 3 ont deja un tube direct (parallele : on additionne)
                C13 = C13 + lien
            C12, C23 = 0, 0
        if morts[-1] == 2: C13, C23 = 0, 0   # lumen 3 mort on coupe ses tubes
        # on reprend la resolution avec les nouvelles conditions initiales
        y_new = sol.y[:, -1]
        return lancer(equations, y_new, t_ev, t_max)

lancer(equations, y0, 0, t_max)
t = np.concatenate(temps)

R1, R2, R3, N1, N2, N3 = np.concatenate(valeurs, axis=1)
A1, A2, A3 = aire(R1, g1), aire(R2, g2), aire(R3, g3)

print(f"R final : R1 = {R1[-1]:.2f}, R2 = {R2[-1]:.2f}, R3 = {R3[-1]:.2f} µm")


# ==== Bloc 6 : les 3 figures dans une seule fenetre ====
fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(8, 9), sharex=True)   # 3 lignes, 1 colonne

ax1.plot(t, R1, label="R1")
ax1.plot(t, R2, label="R2")
ax1.plot(t, R3, label="R3")
ax1.set_ylabel("Rayon (µm)")

ax2.plot(t, N1, label="N1")
ax2.plot(t, N2, label="N2")
ax2.plot(t, N3, label="N3")
ax2.set_ylabel("Quantite de solute (Pa·µm²)")

ax3.plot(t, N1/A1, label="C1")
ax3.plot(t, N2/A2, label="C2")
ax3.plot(t, N3/A3, label="C3")
ax3.set_ylabel("Concentration c (Pa)")

for ax in (ax1, ax2, ax3):      # commun aux 3 graphes
    ax.legend()
ax3.set_xlabel("t (min)")             # le temps est le meme pour les 3

fig.suptitle(f"3 lumens, p = {p}")
plt.tight_layout()
plt.show()
