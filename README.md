# Protoatomy


Protoatoms simulator: Intrinsic properties -> Emerging chemical rules.


A classical 2-body potential (Coulomb + repulsion) with a saturation term modulated by polarizability. The optimizer finds the structures with minimal energy; the bonding rules emerge from parameters, they are not imposed.


## How it works


Every protoatom has properties (charge, radius, hardness, polarizability). Energy is the sum of:
- Coulombian attraction
- short range repulsion
- saturation penalty (modulated by polarizability and hardness)


The optimizer (L-BFGS-B with multiple restarts) searches the configuration with minimal energy

## How to use


If you want to create your own world with your own atoms you can do that by creating a yaml file in configs and write the config and the species like shown in default_world.yaml.
To start the simulation you have to go in the check.py file and insert the path of your yaml file in the load_world function (line 6) and then you can insert the protoatoms ids as a list (ex. ["P_pos","s_neg","s_neg"]) in the minimize_structure function in the first slot (line 7) and in the plot_structure function in the first slot (line 9).
In the plt.savefig function insert the path of where you want to save the png of your simulation.


## Example Universe
| id | symbol | charge | radius | hardness | polarizability |
|---|---|---|---|---|---|
| P_pos | P+ | +1.0 | 1.0 | 0.5 | 0.3 |
| s_neg | s- | -0.6 | 0.7 | 0.9 | 0.1 |
| Z_neu | Z0 | +0.3 | 1.2 | 0.2 | 0.8 |


## Emerging rules


'P+' coordinates up to 3 's-':
- 1 's-': 1 bond, r ≈ 2.4
- 2 's-': 2 bonds, linear geometry
- 3 's-': 3 bonds, trigonal geometry
- 4 's-': 3 bonds (the fourth stays free)


The maximum valence emerges from the saturation, it is not imposed.


## Structures


![s-<->P+](structures/s_neg-P_pos.png)
![2s-<->P+](structures/2s_neg-P_pos.png)
![3s-<->P+](structures/3s_neg-P_pos.png)
![4s-<->P+](structures/4s_neg-P_pos-UNSTABLE.png)


## Installation


```bash
pip install -r requirements.txt
python check.py
```


## Limitations


- This does not account for quantum mechanics
- No three body term yet
- No systematic exploration of compositions yet.