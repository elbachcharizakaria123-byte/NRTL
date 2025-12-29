import numpy as np
import matplotlib.pyplot as plt

def nrtl_binary(x1, T, a12, a21, alpha): 
    '''definiton de fonction qui traite le calcul de NRTL de melange composés d'ethanol et l'eau
    -parametre de calcul-
    X1= fraction molaire d'ethanol
    T=temperature en K
    a21 et a12 se sont les parametres d'interaction energetique des composés de melange 
    alpha =paramètre de nonaléatoirité'''

    x2 = 1 - x1
    '''fraction molaire d'eau puisque X1+X2=1'''
    # Paramètres tau
    tau12 = a12 / T
    tau21 = a21 / T
    '''le tau est le parametre d'interaction binaire reduit ,puisuqe le comportement du melange change en fonction de temperature ,
    le modele NRTL a fait diviser l'interaction energetique binaire par la temperature'''
    # Paramètres G
    G12 = np.exp(-alpha * tau12)
    G21 = np.exp(-alpha * tau21)
    '''ce G definit la probabilité relative de trouver une molécule d'un certain type à côté d'une autre
    il est calculer à l'aide d'exp pour etre toujours positive'''

    # ln(gamma1)
    term1_gamma1 = tau21 * (G21 / (x1 + x2 * G21))**2
    term2_gamma1 = tau12 * G12 / (x2 + x1 * G12)**2
    ln_gamma1 = x2**2 * (term1_gamma1 + term2_gamma1)
    # ln(gamma2)
    term1_gamma2 = tau12 * (G12 / (x2 + x1 * G12))**2
    term2_gamma2 = tau21 * G21 / (x1 + x2 * G21)**2
    ln_gamma2 = x1**2 * (term1_gamma2 + term2_gamma2)
    '''dans cette etape , on a clivé  la relation de lngammai à deux parties juste pour faciliter l'ectriture de code 
    et par la suite on a fait la somme des deux termes et on a multiplié par Xi^2 '''
    gamma1 = np.exp(ln_gamma1)
    gamma2 = np.exp(ln_gamma2)
    '''juste on a multiplie lngammai par exp pour enlever le ln pour calculer gammai'''
    return gamma1, gamma2


# Paramètres pour Éthanol (1) – Eau (2)
T = 298.15        # K (25 °C)
a12 = -0.8009
a21 = 1239.5
alpha = 0.3
'''on a poser les constantes pour le calcul'''
# Domaine de composition
x1_range = np.linspace(0.001, 0.999, 100)
'''cette ligne a role de prendre 100 differente fraction molaire d'ethanol de 0.001 jusau'à 0.999'''

gamma1_vals, gamma2_vals = nrtl_binary(x1_range, T, a12, a21, alpha)
'''on a declaré fonction pour  calculer les 100 valeurs de gammai en un seul coup'''
# Affichage des résultats
print("Résultats NRTL pour Éthanol (1) - Eau (2) à T = 25 °C")
print("=" * 60)
print(f"{'x_ethanol':<12} {'gamma_ethanol':<18} {'gamma_eau':<18}")
print("-" * 60)
'''cette partie juste pour afficher les resultats d'une manière claire et organiser'''
for i in [0, 24, 49, 74, 99]:
    '''cette boucle est pour afficher 5 points de fraction d'ethanol  '''
    print(f"{x1_range[i]:<12.3f} {gamma1_vals[i]:<18.4f} {gamma2_vals[i]:<18.4f}")

# Coefficients à dilution infinie
'''cette dilution sert à observer le comportement d'une goutte d'eau dans un plage d'ethanol ou une goutte d'ethanol dans un plage d'eau'''
gamma1_inf = nrtl_binary(0.001, T, a12, a21, alpha)[0] 
''' Calcule de la valeur de gamma_1 quand il n'y a quasiment que de l'eau et le 0 pour recuperer juste '''
gamma2_inf = nrtl_binary(0.999, T, a12, a21, alpha)[1]
'''  Calcule la valeur gamma_2 quand il n'y a quasiment que de l'éthanol '''

print("\nCoefficients à dilution infinie :")
print(f"gamma1^inf (éthanol dans eau) = {gamma1_inf:.4f}")
print(f"gamma2^inf (eau dans éthanol) = {gamma2_inf:.4f}")

# Graphique
plt.figure(figsize=(10, 6))
'''ligne pour preparer espace de tracage de graphe : 10 pouce de large et 6 de haut'''
plt.plot(x1_range, gamma1_vals, 'b-', linewidth=2, label='γ éthanol')
plt.plot(x1_range, gamma2_vals, 'r-', linewidth=2, label='γ eau')
''' axe X represente la fraction molaire et axe Y presente gamma1 et 2  avec b et r les couleurs(bleu et rouge)
 de chaque courbe correspond au ethanol et eau titré par label'''
plt.axhline(y=1, linestyle='--', alpha=0.4)
'''tracage d'une ligne horizontale à gamma=1 d'une maniere discontinus --- . tous ce qui est au dessus de cette ligne montre une 
déviation positive gamma>1 (répulsion entre molécules) '''

plt.xlabel("Fraction molaire d'éthanol, x₁", fontsize=12) 
plt.ylabel("Coefficient d'activité γ", fontsize=12)
'''pour nommer les axes X et Y '''
plt.title("Coefficients d'activité – Système Éthanol / Eau (NRTL, 25 °C)",
          fontsize=13, fontweight='bold')
'''pour poser un titre du graphe en gras'''

plt.legend(fontsize=11)
'''pour Afficher le petit encadré qui dit "bleu = éthanol, rouge = eau'''
plt.grid(True, alpha=0.3)
'''pour le quadrillage en arriere plan de courbe pour faciliter la lecture des valeurs'''
plt.xlim(0, 1)
'''pour aller dans l'axe X  de 0% à 100%'''
plt.ylim(0, max(gamma1_inf, gamma2_inf) * 1.1)

plt.tight_layout()
plt.savefig("nrtl_ethanol_eau.png", dpi=300, bbox_inches='tight')
'''pour enregistrement d'image en haut qualité '''
plt.show()
'''pour l'affichage dans la fenetre'''