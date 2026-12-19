import numpy as np
import matplotlib.pyplot as plt
import mpl_toolkits.mplot3d as Axes3D
COLORS={"P_pos":"tab:red","s_neg":"tab:blue","Z_neu":"tab:green"}
def plot_structure(ids,coords,world,energy=None,ax=None):
    if ax is None:
        fig=plt.figure(figsize=(6,6))
        ax=fig.add_subplot(111,projection="3d")
    for sid,(x,y,z) in zip(ids,coords):
        atom=world.species[sid]
        ax.scatter(x,y,z,s=300,c=COLORS.get(sid,"gray"),edgecolors="black",depthshade=False)
        ax.text(x,y,z,atom.symbol,fontsize=12)
    for i in range(len(coords)):
        for j in range(i+1,len(coords)):
            d=np.linalg.norm(coords[i]-coords[j])
            if d<3.0:
                ax.plot(*zip(coords[i],coords[j]),"k-",alpha=0.4)
    ax.set_title(f"E = {energy:.3f}"if energy is not None else "")
    ax.set_box_aspect([1,1,1])
    return ax


