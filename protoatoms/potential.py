from protoatoms.world import World
import numpy as np
K=3
def energy(coords:np.ndarray,names:list[str],world:World)->float:
    E=0.0
    N=len(coords)
    s=world.config.screening_length
    n=world.config.repulsion_exponent
    for i in range(N):
        a=world.species[names[i]]
        for j in range(i+1,N):
            b=world.species[names[j]]
            r=max(np.linalg.norm(coords[i]-coords[j]),1e-6)
            attr=K*a.charge*b.charge/(r+s)
            rep=((a.radius+b.radius)/r)**n
            E+=attr+rep
    n_counts=_saturation_count(coords,world.config.saturation_cutoff)
    for i,name in enumerate(names):
        atom=world.species[name]
        E+=(world.config.saturation_scale*atom.hardness*n_counts[i]**2/(1.0+atom.polarizability))
    return E
def gradient(coords:np.ndarray,names:list[str],world:World)->np.ndarray:
    N=len(coords)
    G=np.zeros((N,3))
    s=world.config.screening_length
    n=world.config.repulsion_exponent
    for i in range(N):
        a=world.species[names[i]]
        for j in range(i+1,N):
            b=world.species[names[j]]
            d=coords[i]-coords[j]
            r=max(np.linalg.norm(d),1e-6)
            dAttr_dr=-K*a.charge*b.charge/(r+s)**2
            dRep_dr=-n*((a.radius+b.radius)**n)/r**(n+1)
            dE_dr=dAttr_dr+dRep_dr
            g=dE_dr*(d/r)
            G[i]+=g
            G[j]-=g
    n_counts=_saturation_count(coords,world.config.saturation_cutoff)
    G_sat=_saturation_gradient(coords,names,world,n_counts,world.config.saturation_cutoff)
    G+=G_sat
    return G
def _saturation_count(coords,r_cut):
    N=len(coords)
    n=np.zeros(N)
    for i in range(N):
        for j in range(N):
            if i==j:
                continue
            r=np.linalg.norm(coords[i]-coords[j])
            n[i]+=np.exp(-(r/r_cut)**2)
    return n
def _saturation_gradient(coords,names,world,n_counts,r_cut):
    N=len(coords)
    G=np.zeros((N,3))
    for i in range(N):
        ai=world.species[names[i]]
        for j in range(i+1,N):
            d=coords[i]-coords[j]
            aj=world.species[names[j]]
            r=max(np.linalg.norm(d),1e-6)
            w=np.exp(-(r/r_cut)**2)
            dw_dr=-2*r/r_cut**2*w
            coeff=(world.config.saturation_scale*2*(ai.hardness*n_counts[i]/(1.0+ai.polarizability)+aj.hardness*n_counts[j]/(1.0+aj.polarizability))*dw_dr)
            g=coeff*(d/r)
            G[i]+=g
            G[j]-=g
    return G
