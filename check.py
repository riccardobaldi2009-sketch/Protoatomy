import numpy as np
import matplotlib.pyplot as plt
from protoatoms.world import load_world
from protoatoms.optimize import minimize_structure
from protoatoms.plot3d import plot_structure
world=load_world("configs/default_world.yaml")
coords, E = minimize_structure(["P_pos","s_neg","s_neg","s_neg","s_neg"], world, n_restarts=20, seed=0)
print(f"E = {E:.4f}")
plot_structure(["P_pos","s_neg","s_neg","s_neg","s_neg"], coords, world, E)
plt.savefig("structures/4s_neg-P_pos-UNSTABLE")
plt.show()

