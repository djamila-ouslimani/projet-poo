# réalisé par :
_ouslimani djamila 
_senani mouni
# Physique statistique : ensemble canonique

Projet de physique statistique (L3 Physique fondamentale, USTHB), écrit en Python avec une approche orientée objet.

On étudie un système de **N particules indépendantes et discernables**, en équilibre avec un thermostat à la température T. Chaque particule peut occuper deux niveaux d'énergie, 0 et ε (système à deux niveaux).

## Ce que calcule le programme

- la fonction de partition d'une particule, z = 1 + e^(−βε), avec β = 1/(k_B T)
- la fonction de partition totale, Z = z^N
- l'énergie moyenne, ⟨E⟩ = Nε / (e^(βε) + 1)
- la capacité calorifique, C_V = N k_B x² eˣ / (eˣ + 1)², avec x = βε
- les limites T → 0 et T → ∞, et le maximum de C_V (anomalie de Schottky)

Pour chaque grandeur, le script affiche la valeur calculée par le code et celle de la formule analytique, afin de les comparer.

## Structure du code

- `SystemeCanonique` : classe mère abstraite. Elle contient tous les calculs communs (`z`, `Z`, `populations`, `energie_moyenne`, `capacite_calorifique`), qui ne dépendent que de la liste des niveaux d'énergie.
- `DeuxNiveaux` : classe fille. Elle définit seulement `niveaux()`, qui renvoie les énergies [0, ε].

Pour ajouter un autre système, il suffit d'écrire une nouvelle classe fille qui définit `niveaux()`.

## Utilisation

```bash
pip install -r requirements.txt
python projet_physique_stat.py
```

Le script affiche la résolution (questions Q1 à Q5) dans le terminal, puis trace trois graphes : l'énergie moyenne, la capacité calorifique et les populations des deux niveaux. La figure est enregistrée dans `graphes.png`.

## Remarques

- Les unités sont choisies telles que ε = k_B = 1.
- `T` doit être un scalaire (pas un tableau) dans les méthodes de la classe.
