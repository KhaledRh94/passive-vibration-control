# Contrôle passif des vibrations : shunt piézoélectrique et TMD

![MATLAB](https://img.shields.io/badge/MATLAB-simulation-0076A8) ![Patran/Nastran](https://img.shields.io/badge/MSC-Patran%20%2F%20Nastran-c8102e) ![Python](https://img.shields.io/badge/Python-NumPy%20%7C%20Matplotlib-3776AB?logo=python&logoColor=white) ![IPSA](https://img.shields.io/badge/IPSA-Ci421a-0b3d91)

Étude de deux solutions **passives** pour atténuer une résonance :
- **l'amortisseur à masse accordée (TMD)**, une solution purement mécanique, optimisée selon **Den Hartog** ;
- **le shunt piézoélectrique RL**, son équivalent électromécanique : un patch PZT relié à une résistance et une inductance.

Le projet combine une étude bibliographique (10 articles), une modélisation analytique et MATLAB, une validation par éléments finis sous **Patran/Nastran** et une comparaison technologique entre les deux solutions.

> Projet académique du cours Ci421a, IPSA (mai 2026), réalisé par Khaled Rahmani et Thomas Dumond.

## Sommaire
- [Principe : un oscillateur secondaire accordé](#principe--un-oscillateur-secondaire-accordé)
- [TMD optimisé selon Den Hartog](#tmd-optimisé-selon-den-hartog)
- [Shunt piézoélectrique RL](#shunt-piézoélectrique-rl)
- [Validation par éléments finis](#validation-par-éléments-finis-patrannastran)
- [TMD ou shunt piézoélectrique ?](#tmd-ou-shunt-piézoélectrique-)

## Principe : un oscillateur secondaire accordé

Les deux dispositifs ajoutent un **résonateur secondaire accordé** sur la fréquence à atténuer. Ce résonateur oscille en opposition de phase et crée une **anti-résonance**. Une fois ramenées sur un mode propre, leurs équations sont identiques :

| TMD mécanique | Shunt RL piézoélectrique | Rôle |
|---|---|---|
| Masse m | Inductance L | Inertie du résonateur |
| Raideur k | 1 / Cₚ (capacité du patch) | Rappel |
| Amortisseur c | Résistance R | Dissipation |
| Déplacement x₂ | Charge Q | Variable secondaire |

<p align="center"><img src="figures/schema_tmd.png" width="45%" alt="Schéma du TMD"></p>

## TMD optimisé selon Den Hartog

Structure principale : M = 100 kg, K = 50 kN/m, fₙ = 3,559 Hz. Rapport de masse **µ = 3 %**. La méthode des **points fixes** de Den Hartog donne l'accord et l'amortissement optimaux :

| Paramètre | Formule | Valeur |
|---|---|---|
| Masse du TMD | m = µM | 3 kg |
| Accord optimal | f = 1 / (1 + µ) | ωₐ = 21,71 rad/s |
| Raideur | k = m ωₐ² | 1 413,9 N/m |
| Amortissement optimal | ζ = √(3µ / 8(1+µ)³) | 0,1015 |
| Coefficient visqueux | c = 2 m ωₐ ζ | 13,22 N·s/m |

<p align="center"><img src="figures/tmd_frf.png" width="70%" alt="FRF avec et sans TMD"></p>

Le pic de résonance est remplacé par **deux pics de même hauteur, à 3,28 Hz et 3,73 Hz**. L'amplitude maximale tombe à **3,3·10⁻⁴ m**, ce qui correspond à la valeur théorique x_st·√(1 + 2/µ).

### Étude paramétrique
<p align="center"><img src="figures/tmd_etude_parametrique.png" width="100%" alt="Étude paramétrique"></p>

- **Rapport de masse :** plus µ est grand, meilleure est l'atténuation, mais au prix de masse ajoutée. Les valeurs pratiques vont de 2 à 10 %.
- **Accord en fréquence :** c'est le paramètre le plus sensible. Un désaccord de ±5 % fait remonter nettement l'un des deux pics.
- **Amortissement :** s'il est trop faible, deux pics aigus apparaissent. S'il est trop fort, le TMD se « fige » et l'on retrouve un pic unique. L'optimum de Den Hartog égalise les deux pics.

## Shunt piézoélectrique RL

La structure est une poutre encastrée-libre en aluminium (170 × 20 × 2 mm), équipée de deux patchs PZT près de l'encastrement. L'énergie suit le chemin suivant :

*vibration → déformation du patch → charge électrique → dissipation dans R*

L'efficacité dépend du **coefficient de couplage effectif** k²_eff = (f²_oc − f²_sc) / f²_oc, calculé à partir des fréquences en circuit ouvert (f_oc) et en court-circuit (f_sc).

<p align="center"><img src="figures/shunt_frf.png" width="70%" alt="FRF du shunt piézoélectrique"></p>

Ce modèle à un mode utilise un couplage illustratif k_eff = 10 % (valeur typique). On y compare :
- le **shunt résistif**, simple et large bande, qui atténue d'environ 11 dB ;
- le **shunt RL accordé** selon Thomas et al. (2012), avec L = 1/(Cₚω²_oc) et R = √(3/2)·k / (Cₚω_oc), qui atténue d'environ **31 dB**.

Le shunt RL produit exactement la signature d'un TMD : une anti-résonance encadrée de deux pics.

## Validation par éléments finis (Patran/Nastran)

- **TMD :** modèle à éléments scalaires (CELAS1, CDAMP1), résolu en réponse fréquentielle modale (SOL 111). Les fréquences de résonance et les pics avec TMD concordent avec le calcul analytique à **moins de 0,1 %** près.
- **Poutre :** modèle 1D (500 éléments BAR2) et modèle 3D (2 000 éléments HEXA8).
  - Les 4 premiers modes de flexion dans l'épaisseur s'écartent de moins de 0,5 % entre les deux modèles, et de moins de 1,3 % par rapport à la théorie.
  - Les modes de flexion dans la largeur s'écartent jusqu'à 12 % de la théorie : ce sont les effets de cisaillement (Timoshenko), qu'Euler-Bernoulli néglige.
- **Shunt :** le shunt agit de façon sélective en fréquence. Hors de la fréquence accordée, la contrainte est la même avec ou sans shunt.

## TMD ou shunt piézoélectrique ?

| Critère | TMD | Shunt RL |
|---|---|---|
| Plage de fréquences | 0,1 – 100 Hz | 10 Hz – 100 kHz |
| Masse ajoutée | 1 – 10 % de la masse modale | Quasi nulle |
| Encombrement | Important | Patch de moins de 1 mm d'épaisseur |
| Robustesse au désaccord | Bonne | Sensible : l'inductance doit être bien accordée |
| Domaines privilégiés | Génie civil, machines lourdes | **Aéronautique**, turbomachines, MEMS |

## Contenu du dépôt
```
├── src/controle_passif.py   # TMD (Den Hartog, étude paramétrique) et shunt RL sur un mode
├── figures/                 # figures générées et figures du rapport
└── rapport/                 # rapport complet (PDF) avec l'étude bibliographique
```

```bash
pip install -r requirements.txt
python src/controle_passif.py
```

**Outils :** MATLAB · MSC Patran / Nastran (SOL 103, SOL 111) · Python
