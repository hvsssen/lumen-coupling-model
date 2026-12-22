# VERSION EN UNITES REELLES : longueur = µm, temps = minute, pression = Pa
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt

# ==== Bloc 1 : les parametres ====

# --- deja dans le modele sans osmose ---
C12 = 8e-4       # µm^2/(min*Pa)  conductivite du pont entre les deux lumens
gamma1 = 1000.0  # Pa*µm  tension de la paroi du lumen 1
gamma2 = 1000.0  # Pa*µm  tension de la paroi du lumen 2
gammaC = 1000.0  # Pa*µm  tension de la jonction cellule-cellule
R1_0 = 3.0       # µm  rayon initial du lumen 1 (le petit)
R2_0 = 4.0       # µm  rayon initial du lumen 2 (le grand)
t_max = 1000.0    # min  duree de la simulation

# --- nouveaux, pour l'osmose ---
Lv = 2e-5        # µm/(min*Pa)  permeabilite de la paroi a l'eau (À quelle vitesse l'eau traverse-t-elle la paroi ?)
c0 = 7.7e5        # Pa  concentration en solute a l'exterieur (300 mOsm * R * T) {Quelle est la concentration dehors ?}

# ==== Bloc 2 : la geometrie ====

# angle de contact (equilibre des forces au coin) : cos(theta) = gammaC / (2*gamma)
theta1 = np.arccos(gammaC / (2 * gamma1))
theta2 = np.arccos(gammaC / (2 * gamma2))

# facteur de forme : A = g * R^2
g1 = 2 * theta1 - np.sin(2 * theta1)
g2 = 2 * theta2 - np.sin(2 * theta2)

def aire(R, g):
    return g * R**2

# nouveau : longueur de paroi par laquelle l'eau peut entrer (deux arcs)
def perimetre(R, theta):
    return 4 * theta * R  #ca correspond a 2*2*theta*R = arc1 + arc2

p = 2000.0        # Pa*µm/min  pompe : soluté ajouté par unité de longueur de paroi et de temps (0 = pas de pompe)

# ==== Bloc 3 : les conditions initiales ====

# aires de depart
A1_0 = aire(R1_0, g1)
A2_0 = aire(R2_0, g2)

# solute present au depart : on suppose chaque lumen a l'equilibre pour l'eau,
# c'est-a-dire  c - c0 = gamma/R , avec c = N/A
N1_0 = A1_0 * (c0 + gamma1 / R1_0)
N2_0 = A2_0 * (c0 + gamma2 / R2_0)

# les 4 inconnues au temps t = 0
y0 = [R1_0, R2_0, N1_0, N2_0]

#### Bloc 4 : les equations differentielles ====
def equations(t, y):
    R1, R2, N1, N2 = y

    A1, A2 = aire(R1, g1), aire(R2, g2)
    c1, c2 = N1 / A1, N2 / A2
    P1, P2 = gamma1 / R1, gamma2 / R2
    J12 = C12 * (P1 - P2)
    c_amont = c1 if J12 > 0 else c2 # la concentration transfere dun lumen a un autre 

    # flux deau qui entre dans la lumen par osmose a travers de la paroi
    # on peut bien distinguer que la quantite sera positive ca veut dire la quantite deau qui
    # entre dans le lumen 1 depend de la differnce force dattraction de leau par le soluté (sel) 
    # et la force de laplace qui est la force de pression qui pousse leau a sortir du lumen 1
    eau_paroi1 = Lv * perimetre(R1, theta1) * ((c1 - c0) - gamma1 / R1) 
    eau_paroi2 = Lv * perimetre(R2, theta2) * ((c2 - c0) - gamma2 / R2)
    # flux deau qui entre dans la lumen par osmose a travers de la paroi
    # si J12 > 0 : le liquide va de 1 vers 2 donc dA1/dt doit decroitre et dA2/dt doit croitre et vice versa 
        #dA1_dt = eau_paroi1 - J12
        #dA2_dt = eau_paroi2 + J12
    # pour lajout de pompe faut aussi inclure le flux deau qui entre dans la lumen par osmose a travers de la paroi
    dA1_dt = eau_paroi1 - J12 
    dA2_dt = eau_paroi2 + J12 

    # si J12 > 0 : le liquide va de 1 vers 2 donc dN1/dt doit decroitre et dN2/dt doit croitre et vice versa
    dN1_dt = p * perimetre(R1, theta1) - J12 * c_amont
    dN2_dt = p * perimetre(R2, theta2) + J12 * c_amont
    
    # les inconnues sont R1, R2, N1, N2 donc on doit exprimer dR1/dt et dR2/dt
    # vu que A1 = g1 * R1^2 et A2 = g2 * R2^2, on a dA1/dt = 2*g1*R1*dR1/dt et dA2/dt = 2*g2*R2*dR2/dt
    dR1_dt = dA1_dt / (2 * g1 * R1)
    dR2_dt = dA2_dt / (2 * g2 * R2)
    return [dR1_dt, dR2_dt, dN1_dt, dN2_dt]


# ==== Bloc 5 : la resolution ====

def lumen_vide(t, y):
    return min(y[0], y[1]) - 1e-3
lumen_vide.terminal = True

# precision tres fine (LSODA) : c0 est ~1000 fois plus grand que gamma/R
solution = solve_ivp(
    equations,
    (0, t_max),
    y0,
    events=lumen_vide,
    method="LSODA",
    rtol=1e-10,
    atol=[1e-9, 1e-9, 1e-3, 1e-3],
    dense_output=True,
)

t = np.linspace(0, solution.t[-1], 400)
R1, R2, N1, N2 = solution.sol(t)
print ("final R1, R2, N1, N2 = ", R1[-1], R2[-1], N1[-1], N2[-1])
A1, A2 = aire(R1, g1), aire(R2, g2)
c1, c2 = N1 / A1, N2 / A2

if solution.t_events[0].size > 0:
    print(f"Un des deux lumens se vide a t = {solution.t_events[0][0]:.1f} min")
print(f"Aire totale A1+A2 : {A1[0]+A2[0]:.3f} -> {A1[-1]+A2[-1]:.3f} µm²")
print(f"Solute total N1+N2 : {N1[0]+N2[0]:.3f} -> {N1[-1]+N2[-1]:.3f}")


# ==== Bloc 7 : les figures (celles de la diapo 16) ====
fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(6, 8), sharex=True)

ax1.plot(t, R1, label="R1")
ax1.plot(t, R2, label="R2")
ax1.set_ylabel("Rayon (µm)")
ax1.legend()

ax2.plot(t, N1, label="N1")
ax2.plot(t, N2, label="N2")
ax2.set_ylabel("Soluté N (Pa·µm²)")
ax2.legend()

ax3.plot(t, c1 - c0, label="c1 - c0")
ax3.plot(t, c2 - c0, label="c2 - c0")
ax3.set_ylabel("Pression osmotique c - c0 (Pa)")
ax3.set_xlabel("t (min)")
ax3.legend()

fig.suptitle(f"2 lumens, p = {p}")
plt.tight_layout()
plt.show()

# ==== Bloc 8 : on fait varier la pompe p ====
liste_p = [0, 2000, 4000, 6000, 6800,6900,6950,6956.2,6960,6975, 7000, 7500]   # Pa*µm/min

for p in liste_p:          # equations() utilise ce p
    solution = solve_ivp(equations, (0, t_max), y0, events=lumen_vide, method="LSODA",
                         rtol=1e-10, atol=[1e-9, 1e-9, 1e-3, 1e-3])
    if solution.t_events[0].size > 0:
        print(f"p = {p:<5} : un lumen se vide a t = {solution.t_events[0][0]:.0f} min")
    else:
        print(f"p = {p:<5} : aucun lumen ne se vide")

    plt.figure()           # une nouvelle figure pour ce p
    plt.plot(solution.t, solution.y[0], label="R1 (3 µm)")
    plt.plot(solution.t, solution.y[1], label="R2 (4 µm)")
    plt.title(f"p = {p}")
    plt.xlabel("t (min)")
    plt.ylabel("Rayon (µm)")
    plt.legend()

plt.show()
