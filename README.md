# Coalescence de microlumens : Laplace, osmose et pompe à soluté

Modèle numérique (équations différentielles ordinaires) de la façon dont de petites poches de liquide, les **lumens**, se vident les unes dans les autres jusqu'à n'en laisser qu'une. Il est inspiré du blastocèle de l'embryon de souris :

> J. G. Dumortier *et al.*, *Hydraulic fracturing and active coarsening position the lumen of the mouse blastocyst*, **Science** 365, 465-468 (2019). [doi:10.1126/science.aaw7709](https://doi.org/10.1126/science.aaw7709)

Les calculs sont en **unités réelles** (µm, minute, Pa) pour comparer les résultats aux mesures de l'article : pression ≈ 300 Pa, vidange d'un microlumen en ≈ 65 min.

**Le détail, les équations et les résultats sont dans le notebook : [`lumens_blastocele.ipynb`](lumens_blastocele.ipynb).**

## Le modèle

Chaque lumen est une lentille 2D de rayon de courbure $R$ et d'aire $A = g R^2$. Quatre ingrédients :

| Ingrédient | Équation |
|---|---|
| Pression de Laplace | $P_i = \gamma_i / R_i$ : plus un lumen est petit, plus sa pression est forte |
| Écoulement dans un tube | $J_{ij} = C_{ij}\,(P_i - P_j)$, l'eau emporte son soluté |
| Eau à travers la paroi (osmose) | $\dfrac{dA}{dt} = L_v\,\ell\left[(c - c_0) - \dfrac{\gamma}{R}\right]$ |
| Pompe à soluté | $\dfrac{dN}{dt} = p\,\ell$, avec $c = N / A$ |

Quand un lumen disparaît au milieu d'une chaîne, il devient un tuyau : ses deux tubes se mettent en série (règle de l'article). Les inconnues sont les rayons $R_i$ et les quantités de soluté $N_i$. L'intégration se fait avec `scipy.integrate.solve_ivp`, avec détection d'événement quand un lumen se vide.

## Résultats

**2 lumens sans pompe.** Le petit lumen se vide dans le gros en 63,8 min. L'aire totale $A_1 + A_2$ reste constante : c'est le mûrissement d'Ostwald.

![2 lumens sans pompe](figures/1_deux_lumens_sans_pompe.png)

**2 lumens avec pompe ($p = 2000$).** La pompe ajoute du soluté, donc de l'eau entre par osmose : la disparition est **ralentie** (78 min au lieu de 64).

![2 lumens avec pompe](figures/2_deux_lumens_avec_pompe.png)

**Un seuil de pompe.** Plus la pompe est forte, plus la disparition est lente (340 min à $p = 6800$). Au-delà de $p^* \approx 6960$ Pa·µm/min, plus aucun lumen ne disparaît : les deux grossissent. L'article trouve aussi un seuil de pompage.

![Seuil de pompe](figures/3_seuil_de_pompe.png)

**3 lumens avec pompe.** La forme du réseau compte. Dans un **triangle**, il ne reste qu'un lumen (disparitions à 32 et 491 min). Dans une **chaîne**, deux lumens survivent et grossissent ensemble.

![3 lumens en triangle](figures/4_trois_lumens_triangle.png)
![3 lumens en chaîne](figures/5_trois_lumens_chaine.png)

## Contenu du dépôt

| Fichier | Rôle |
|---|---|
| [`lumens_blastocele.ipynb`](lumens_blastocele.ipynb) | notebook complet : lois, hypothèses, 3 modèles, discussion |
| [`scripts/lumen_two_odes_unites.py`](scripts/lumen_two_odes_unites.py) | 2 lumens sans pompe |
| [`scripts/deux_lumens_avec_osmose_unites.py`](scripts/deux_lumens_avec_osmose_unites.py) | 2 lumens avec osmose et pompe, recherche du seuil |
| [`scripts/trois_lumens_unites.py`](scripts/trois_lumens_unites.py) | 3 lumens, chaîne ou triangle |
| [`figures/`](figures) | figures ci-dessus |

## Utilisation

```bash
pip install numpy scipy matplotlib jupyter
jupyter notebook lumens_blastocele.ipynb      # ou : python scripts/trois_lumens_unites.py
```

Lancer les scripts depuis la racine du dépôt.

## Limites

- Seulement 2 ou 3 lumens, alors que l'article simule un réseau de centaines de microlumens.
- Les paramètres $c_0$, $L_v$ et $R$ sont des hypothèses. $C_{12}$ et $p$ sont ajustés (aucune valeur mesurée) : les temps sont des ordres de grandeur.
- L'article pompe directement du liquide ; ici on pompe du soluté et l'eau suit par osmose.
- Pas de diffusion du soluté, ni de fuite : sans équilibre pour $p > 0$.
- Un lumen vide au bout d'un triangle coupe simplement ses tubes (l'article relierait ses deux voisins).
