from protoatoms.world import World
from protoatoms.potential import energy,gradient
import numpy as np
from scipy.optimize import minimize
def random_coords(names:list[str],world:World,rng:np.random.Generator)->np.ndarray:
    N=len(names)
    r_avg=np.mean([world.species[n].radius for n in names])
    R=r_avg*(N**(1/3))*2.0
    v=rng.normal(size=(N,3))
    v/=np.linalg.norm(v,axis=1,keepdims=True)
    r=R*rng.uniform(0,1,size=N)**(1/3)
    return v*r[:,None]
def _energy_flat(x,names,world):
    return energy(x.reshape(-1,3),names,world).ravel()
def _gradient_flat(x,names,world):
    return gradient(x.reshape(-1,3),names,world).ravel()
def minimize_structure(
        names:list[str],
        world:World,
        n_restarts:int=10,
        seed:int|None=None,
        maxiter:int=500
)->tuple[np.ndarray,float]:
    rng=np.random.default_rng(seed)
    N=len(names)
    bounds=[(-10.0,10.0)]*(3*N)
    best_coords:np.ndarray|None=None
    best_energy:float=np.inf
    for k in range(n_restarts):
        coords0=random_coords(names,world,rng)
        try:
            res=minimize(
                fun=_energy_flat,
                x0=coords0.ravel(),
                args=(names,world),
                jac=_gradient_flat,
                method="L-BFGS-B",
                options={"maxiter":maxiter},
                bounds=bounds
            )
        except Exception as e:
            print(f"[restart {k}] eccezione: {type(e).__name__}: {e}")
            continue
        if not np.isfinite(res.fun):
            continue
        if res.fun<best_energy:
            best_energy=res.fun
            best_coords=res.x.reshape(-1,3)
    if best_coords is None:
        raise RuntimeError(f"No valid structure found for {names}")
    return best_coords,best_energy
def save_structure(path,names,coords,energy):
    np.savez(path,names=np.array(names),coords=coords,energy=energy)
def load_structure(path):
    d=np.load(path,allow_pickle=True)
    return list(d["names"],d["coords"],float(d["energy"]))
