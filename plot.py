import math
import matplotlib.pyplot as plt
import enumeration
import analysis
import sys

Epsilon = 1

sequence = sys.argv[1]

beta_values = [1.0/5.0, 1.0/4.0, 1.0/3.0, 1.0/2.0, 1.0/1.5, 1.0/1.2, 1.0/1.0, 1.0/0.8, 1.0/0.6]


def calculate_Cv_beta(paths, sequence, Epsilon, Beta):
    """
    Heat capacity from energy fluctuations using Beta:
        Cv = Beta^2 * (<E^2> - <E>^2)
    with Boltzmann weight exp(-Beta * E).
    Assumes k_B = 1.
    """
    Z = 0.0
    avg_E = 0.0
    avg_E2 = 0.0

    for path in paths:
        energy = analysis.hp_contacts(path, sequence, Epsilon)
        weight = math.exp(-Beta * energy)

        Z += weight
        avg_E += energy * weight
        avg_E2 += energy * energy * weight

    avg_E /= Z
    avg_E2 /= Z

    Cv = Beta * Beta * (avg_E2 - avg_E * avg_E)
    return Cv


all_paths = enumeration.enumerate_paths(sequence)

Beta_plot = []
Rg_values = []
Cv_values = []

for Beta in beta_values:
    avg_rg = analysis.average_rg(all_paths, sequence, Epsilon, Beta)
    Cv = calculate_Cv_beta(all_paths, sequence, Epsilon, Beta)

    Beta_plot.append(Beta)
    Rg_values.append(avg_rg)
    Cv_values.append(Cv)

print("Sequence =", sequence)
print("Number of paths =", len(all_paths))
print()
print("Beta    Average_Rg    Cv")

for i in range(len(Beta_plot)):
    print(f"{Beta_plot[i]:.6f}    {Rg_values[i]:.6f}    {Cv_values[i]:.6f}")

print()

plt.figure()
plt.plot(Beta_plot, Rg_values, marker='o')
plt.xlabel("Beta")
plt.ylabel("Average Radius of Gyration")
plt.title("Rg vs Beta for " + sequence)
plt.grid(True)
plt.savefig(sequence + "_Rg_vs_Beta.png")
plt.close()

plt.figure()
plt.plot(Beta_plot, Cv_values, marker='o')
plt.xlabel("Beta")
plt.ylabel("Cv")
plt.title("Cv vs Beta for " + sequence)
plt.grid(True)
plt.savefig(sequence + "_Cv_vs_Beta.png")
plt.close()

print("Saved:", sequence + "_Rg_vs_Beta.png")
print("Saved:", sequence + "_Cv_vs_Beta.png")
