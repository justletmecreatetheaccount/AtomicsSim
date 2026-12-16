# LMECA2600 - Projet 2026 : Réacteur Nucléaire (Simulation)

Ce projet simule la cinétique d'un réacteur à eau pressurisée (PWR) simplifié, avec deux groupes d'énergie neutronique (rapide à 1 MeV, thermique à 0,025 eV).
Il suit l'évolution des noyaux (chaînes uranium, plutonium, thorium, et actinides mineurs), des neutrons et des produits de fission, avec un schéma d'Euler explicite.
Un contrôleur PI pilote les barres de contrôle pour viser une puissance de 3000 MW, et la simulation renvoie le burn-up du combustible.

## Utilisation de l'IA
Des agents Claude (Anthropic) ont été utilisé pour coder `crawler.py` et print_mm_disct.py. Ils ont aussi servi d'assistant dans le développement des fonctions de `halfLife.py`, `crossSection.py`et `molarMass.py`.

Dans `reactorModel.py`, Claude (Anthropic), Gemini, Mistral et chatGPT ont été utilisé pour fournir les fonctions de plot des données. Nous les avons aussi fait relire les fonctions du modèles afin de vérifier leur correspondance à nos équations.

Ce `readme` a été généré par Claude (Anthropic) sur base d'une description des fonctions.

## Imports nécessaires

Python **3.14**.

```bash
pip install numpy matplotlib pandas tqdm requests beautifulsoup4
```

| Bibliothèque | Utilisée dans |
|---|---|
| `numpy` | `reactorModel.py`, `crossSection.py` |
| `matplotlib` | `reactorModel.py`, `crossSection.py` |
| `pandas` | `reactorModel.py` |
| `tqdm` | `reactorModel.py` |
| `requests` | `crawler.py` |
| `beautifulsoup4` | `crawler.py` (importée, mais pas utilisée) |
| `json`, `os`, `re`, `time` | bibliothèque standard |

**Données** :

- `data/<NUCLIDE>_Fission.json` et `data/<NUCLIDE>_Capture.json` : sections efficaces
- `data/<NUCLIDE>_Decay.json` : données de désintégration
- `data/nuC_pages/` : pages HTML téléchargées par `crawler.py`
- `figures/` : dossier à créer avant d'utiliser `save=True` (pour les fonctions de plot.)

**Lancement :**

```bash
python project.py
```

## Docs

### `project.py`

Point d'entrée de la simulation.

#### `main()`
Crée le combustible et les produits de fission, affiche les données nucléaires, lance une simulation de 200 s et affiche le burn-up dans le terminal.
- **Entrées :** aucune
- **Sortie :** `None`

---

### `reactorModel.py`

Cœur du modèle. À l'import, le module charge les sections efficaces et les demi-vies de tous les nuclides.

Le vecteur d'état contient 29 variables, dont l'ordre est défini par le dictionnaire `STATE` : 24 noyaux lourds (de Th232 à Cm245), `n_fast`, `n_th`, `FP_str`, `FP` et `Xe5` (Xe135).

#### Classe `Fuel`
Composition du combustible, en fractions.
- `Fuel()`
  - **Entrées :** aucune (par défaut : U235 = 0.03, U238 = 0.97, Pu239 = 0, Th232 = 0)
  - **Sortie :** objet `Fuel`
- `total` (propriété) : somme des fractions.
  - **Sortie :** `float`

#### Classe `FP`
Répartition des produits de fission.
- `FP()`
  - **Entrées :** aucune (par défaut : Xe135 = 0.05, FP = 0.95)
  - **Sortie :** objet `FP`
- `total` (propriété) : somme des fractions.
  - **Sortie :** `float`

#### Classe `Params`
Options du modèle, toutes activées par défaut.
- `Params()`
  - **Entrées :** objet avec les booléens `delayed_neutron`, `control_rod`, `poison`, `actinides`, `thorium`
  - **Sortie :** objet avec les booléens `delayed_neutron`, `control_rod`, `poison`, `actinides`, `thorium`

#### Classe `PID`
Contrôleur PID avec saturation, limite de vitesse et anti-windup.
- `PID(Kp, Ki, Kd)`
  - **Entrées :** `Kp`, `Ki`, `Kd` (`float`) : gains proportionnel, intégral et dérivé
  - **Sortie :** objet `PID`
- `update(error, dt, u_prev, u_min=-inf, u_max=inf, rate=inf)` : calcule la nouvelle commande.
  - **Entrées :** `error` (erreur au temps t), `dt` (pas de temps [s]), `u_prev` (commande précédente), `u_min` et `u_max` (bornes), `rate` (variation maximale par seconde)
  - **Sortie :** `u` (`float`), la nouvelle commande

#### `function(t, X, u, FP_class, params)`
Second membre du système d'équations différentielles.
- **Entrées :**
  - `t` (`float`) : temps [s]
  - `X` (array de 29 valeurs) : vecteur d'état
  - `u` (`float`) : position des barres de contrôle, entre 0 et 1
  - `FP_class` (`FP`) : répartition des produits de fission
  - `params` (`Params`) : options du modèle
- **Sortie :** tuple de 30 valeurs : les 29 dérivées, puis la puissance totale [MW]

#### `euler_explicite(f, y0, t0, tf, P_target, pid, FPCompo, params)`
Intègre le système avec Euler explicite (pas `dt = 1e-4 s`) et applique le PID à chaque pas.
- **Entrées :**
  - `f` (fonction) : second membre, ici `function`
  - `y0` (array) : état initial
  - `t0`, `tf` (`float`) : temps initial et final [s]
  - `P_target` : puissance visée [MW]
  - `pid` (`PID`) : contrôleur
  - `FPCompo` (`FP`) et `params` (`Params`)
- **Sorties :** `t` (temps), `y` (états, une ligne par pas), `u` (commandes), `P` (puissances [MW]), tous des arrays

#### `compute_initial_conditions(fuelCompo, m_fuel)`
Convertit la composition du combustible (sous forme d'oxydes) en masses et en nombres de noyaux lourds.
- **Entrées :** `fuelCompo` (`Fuel`), `m_fuel` (`float`) : masse totale de combustible [kg]
- **Sorties :** `m` (dict des masses [kg]), `N` (dict des nombres de noyaux), avec les clés `U5`, `U8`, `Pu9`, `Th2`

#### `reactorModel(fuelCompo, FPCompo, t_final, n_th_init, n_fa_init, mTot, params=Params())`
Fonction principale : prépare l'état initial, lance la simulation et calcule le burn-up.
- **Entrées :**
  - `fuelCompo` (`Fuel`) : composition du combustible
  - `FPCompo` (`FP`) : répartition des produits de fission
  - `t_final` (`float`) : durée de la simulation [s]
  - `n_th_init`, `n_fa_init` (`float`) : neutrons thermiques et rapides initiaux, par unité de volume (`project.py` divise par `V`)
  - `mTot` (`float`) : masse initiale de combustible [kg]
  - `params` (`Params`) : options du modèle
- **Sortie :** burn-up final (`float`) [MWj/kg de métal lourd]

#### `compute_multiplication_factor(n_fast, n_th)`
Estime le facteur de multiplication comme le rapport du nombre total de neutrons entre deux pas successifs.
- **Entrées :** `n_fast`, `n_th` (arrays de taille N)
- **Sortie :** `k_eff` (array de taille N-1)

#### `compute_reactivity(k)`
Calcule la réactivité `(k - 1) / k`.
- **Entrées :** `k` (`float` ou array) : facteur de multiplication
- **Sortie :** réactivité, de même forme que `k`

#### `save_data(t, y, u, P)`
Enregistre le temps, la puissance et l'état dans `ResultTH.csv` (`u` n'est pas enregistré).
- **Entrées :** `t`, `y`, `u`, `P` (arrays renvoyés par `euler_explicite`)
- **Sortie :** `DataFrame` pandas

#### Affichage et graphiques

- `print_data(fuelCompo)` : affiche dans la console les paramètres généraux, les sections efficaces, les demi-vies et la composition initiale.
- `plot_results(t, y, isotopes, power, control, title, save, save_name)` : trace l'évolution des isotopes choisis et des neutrons, avec la puissance et la commande en option.
- `plot_simple_result(t, y, save)` : trace U235, U238, U239, Np239, Pu239 et Pu240, avec les neutrons.
- `plot_actinides(t, y, save)` : trace les actinides de Pu241 à Cm245, avec les neutrons.
- `plot_k(t, y, save)` : trace le facteur de multiplication au cours du temps.
- `plot_n(t, y, save)` : trace les neutrons rapides et thermiques.
- `plot_control_and_power(t, u, P, save)` : trace la puissance thermique, sa cible et la commande.
- `plot_absorption_shares(t, y, save)` : trace la part de chaque espèce dans l'absorption totale des neutrons.
- `plot_halflives(save)` : trace les demi-vies en barres, comparées à la fenêtre de simulation de 200 s.

---

### `crossSection.py`

Lecture et interpolation des sections efficaces.

#### `load_endf_section(file_name)`
Charge le premier jeu de données d'un fichier JSON ENDF.
- **Entrées :** `file_name` (`str`) : chemin du fichier
- **Sorties :** `E` (array, énergies [eV]), `Sig` (array, sections efficaces [barn]), `ds` (dict du jeu de données), `lin` (`bool`, vrai si le fichier indique une interpolation linéaire)

#### `interpolate_cross_section(E, Sig, E_query, lin)`
Interpole la section efficace aux énergies demandées, en log-log ou en linéaire.
- **Entrées :** `E`, `Sig` (arrays de la table), `E_query` (scalaire, liste ou array d'énergies [eV]), `lin` (`bool`)
- **Sortie :** `sigma` (array [barn]) ; une erreur est levée si une énergie sort de la table

#### `crossSection(X, Transfo, E_neutron)`
Renvoie la section efficace d'un nuclide pour une réaction donnée (interpolation log-log).
- **Entrées :** `X` (`str`, ex. `'U235'`), `Transfo` (`'Fission'` ou `'Capture'`), `E_neutron` (scalaire, liste ou array [eV])
- **Sortie :** array des sections efficaces [barn], même pour une énergie scalaire

#### Graphiques

- `plot_fission_thresholds()` : trace les sections efficaces de fission de U235, U238, Th232 et Pa233 en fonction de l'énergie.

---

### `halfLife.py`

#### `halfLife(X, Transfo)`
Renvoie la demi-vie d'un nuclide qui possède le mode de désintégration demandé.
- **Entrées :** `X` (`str`, ex. `'U235'`), `Transfo` (`'Alpha'`, `'BetaMinus'`, `'BetaPlus'` ou `'Gamma'`)
- **Sortie :** demi-vie du nuclide [s] (valeur `T12s` du fichier), ou `-1` si ce mode n'existe pas pour ce nuclide

---

### `molarMass.py`

Contient le dictionnaire `molar_masses` (masses molaires en kg/mol).

#### `molarMass(X)`
Renvoie la masse molaire d'un nuclide.
- **Entrées :** `X` (`str`, ex. `'U235'`, "ignore case"; le neutron s'écrit `'N1'`)
- **Sortie :** masse molaire [kg/mol], ou `0` avec un avertissement si l'espèce est inconnue

---

### `print_mm_dict.py`

Script qui construit le dictionnaire des masses molaires à partir des pages HTML de `data/nuC_pages/`. Il s'exécute dès l'import ; l'affichage final est commenté.

#### `parse_element_page(text, store)`
Extrait les masses des nuclides d'une page et les ajoute au dictionnaire.
- **Entrées :** `text` (`str`, HTML de la page), `store` (`dict` à compléter)
- **Sortie :** `store` complété, avec des clés en majuscules et des valeurs en kg/mol

---

### `crawler.py`

Script sans fonction : télécharge les 119 pages d'éléments (0 à 118) du site NuC de la JAEA dans `data/nuC_pages/`, à raison d'environ une page par seconde.