"""
Physique statistique - ensemble canonique (projet POO)

Système : N particules indépendantes et discernables.
On étudie : un système à deux niveaux (0, eps).

Le programme :
  1. affiche la résolution (questions Q1 à Q5) dans le terminal,
  2. trace les graphes.

Lancer :  python projet_physique_stat.py
Dépendances : numpy, matplotlib
"""
from abc import ABC, abstractmethod

import matplotlib.pyplot as plt
import numpy as np


# ======================================================================
# Classes
# ======================================================================
class SystemeCanonique(ABC):
    """Classe mère abstraite : N particules indépendantes, température T."""

    def __init__(self, N=1, kB=1.0):
        self.N = N
        self.kB = kB

    @abstractmethod
    def niveaux(self):
        """Énergies d'une particule (tableau numpy). Chaque fille le définit."""

    def z(self, T):
        """Fonction de partition d'une particule : somme de exp(-E / kB T)."""
        return np.sum(np.exp(-self.niveaux() / (self.kB * T)))

    def Z(self, T):
        """Fonction de partition totale : Z = z^N."""
        return self.z(T) ** self.N

    def populations(self, T):
        """Probabilité p_i d'occuper chaque niveau."""
        return np.exp(-self.niveaux() / (self.kB * T)) / self.z(T)

    def energie_moyenne(self, T):
        """<E> = N * somme des E_i * p_i."""
        return self.N * np.sum(self.niveaux() * self.populations(T))

    def capacite_calorifique(self, T):
        """C_V = N * variance de l'énergie / (kB T^2)."""
        E, p = self.niveaux(), self.populations(T)
        variance = np.sum(E**2 * p) - np.sum(E * p) ** 2
        return self.N * variance / (self.kB * T**2)


class DeuxNiveaux(SystemeCanonique):
    def __init__(self, N=1, eps=1.0):
        super().__init__(N)
        self.eps = eps

    def niveaux(self):
        return np.array([0.0, self.eps])


# ======================================================================
# Résolution affichée dans le terminal
# ======================================================================
def titre(texte):
    print("\n" + "=" * 70)
    print(texte)
    print("=" * 70)


def resoudre_deux_niveaux():
    N, eps = 100, 1.0
    s = DeuxNiveaux(N=N, eps=eps)
    Ts = [0.1, 0.3, 0.5, 1.0, 2.0, 5.0]

    titre("SYSTÈME À DEUX NIVEAUX (0 et eps), N = 100, eps = kB = 1")

    print("\nQ1. Fonction de partition d'une particule")
    print("    z = e^0 + e^(-beta eps) = 1 + e^(-beta eps),  avec beta = 1/(kB T)")
    print(f"    {'T':>5} | {'z (code)':>10} | {'1+exp(-eps/T)':>14}")
    for T in Ts:
        print(f"    {T:>5} | {s.z(T):>10.5f} | {1 + np.exp(-eps / T):>14.5f}")

    print("\nQ2. Fonction de partition du système (particules indépendantes)")
    print("    Z = z^N")
    print(f"    ln Z(T=1) = N ln z = {N * np.log(s.z(1.0)):.4f}")

    print("\nQ3. Énergie moyenne")
    print("    <E> = -d(ln Z)/d(beta) = N eps / (e^(beta eps) + 1)")
    print(f"    {'T':>5} | {'<E> (code)':>11} | {'formule':>10}")
    for T in Ts:
        formule = N * eps / (np.exp(eps / T) + 1)
        print(f"    {T:>5} | {s.energie_moyenne(T):>11.4f} | {formule:>10.4f}")

    print("\nQ4. Capacité calorifique")
    print("    C_V = d<E>/dT = N kB x^2 e^x / (e^x + 1)^2,  x = eps/(kB T)")
    print(f"    {'T':>5} | {'C_V (code)':>11} | {'formule':>10}")
    for T in Ts:
        x = eps / T
        formule = N * x**2 * np.exp(x) / (np.exp(x) + 1) ** 2
        print(f"    {T:>5} | {s.capacite_calorifique(T):>11.4f} | {formule:>10.4f}")

    print("\nQ5. Limites")
    print(f"    T -> 0   : <E> = {s.energie_moyenne(0.01):.6f}  (-> 0)")
    print(f"               C_V = {s.capacite_calorifique(0.01):.6f}  (-> 0)")
    print("               tout le monde est dans l'état fondamental.")
    print(f"    T -> inf : <E> = {s.energie_moyenne(1e6):.4f}  (-> N eps / 2 = {N * eps / 2})")
    print(f"               C_V = {s.capacite_calorifique(1e6):.2e}  (-> 0)")
    print("               les deux niveaux sont équiprobables.")

    Tfin = np.linspace(0.05, 3, 5000)
    cv = np.array([s.capacite_calorifique(T) for T in Tfin])
    i = cv.argmax()
    print(f"    Maximum de C_V (anomalie de Schottky) : T = {Tfin[i]:.3f} eps/kB, "
          f"C_V/(N kB) = {cv[i] / N:.3f}")


# ======================================================================
# Graphes
# ======================================================================
def tracer(fichier="graphes.png"):
    Ts = np.linspace(0.05, 3, 200)
    fig, ax = plt.subplots(1, 3, figsize=(14, 4))

    systeme = DeuxNiveaux()
    ax[0].plot(Ts, [systeme.energie_moyenne(T) for T in Ts])
    ax[1].plot(Ts, [systeme.capacite_calorifique(T) for T in Ts])
    ax[0].set(title="Énergie moyenne", xlabel="T", ylabel="<E> / N")
    ax[1].set(title="Capacité calorifique", xlabel="T", ylabel="C_V / N")

    p = np.array([DeuxNiveaux().populations(T) for T in Ts])
    ax[2].plot(Ts, p[:, 0], label="niveau 0")
    ax[2].plot(Ts, p[:, 1], label="niveau eps")
    ax[2].set(title="Populations (deux niveaux)", xlabel="T", ylabel="probabilité")
    ax[2].legend()

    fig.tight_layout()
    fig.savefig(fichier, dpi=120)
    plt.show()


# ======================================================================
if __name__ == "__main__":
    resoudre_deux_niveaux()
    print("\nGraphes enregistrés dans graphes.png (fenêtre ouverte)...")
    tracer()
