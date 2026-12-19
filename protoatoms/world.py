from dataclasses import dataclass
import yaml
@dataclass(frozen=True)
class ProtoAtom:
    id:str
    symbol:str
    name:str
    charge:float
    radius:float
    hardness:float
    polarizability:float
@dataclass(frozen=True)
class WorldConfig:
    screening_length:float
    repulsion_exponent:float
    saturation_scale:float
    saturation_cutoff:float
@dataclass
class World:
    species:dict[str,ProtoAtom]
    config:WorldConfig
    def get(self, name:str)->ProtoAtom:
        return self.species[name]
def load_world(path:str)->World:
    with open(path,"r",encoding="utf-8") as file:
        data=yaml.safe_load(file)
    if not isinstance(data,dict):
        raise ValueError(f"{path}: YAML content not valid (expected a map)")
    for key in ("config","species"):
        if key not in data:
            raise ValueError(f"{path}: {key} key is missing")
    species:dict[str,ProtoAtom]={}
    for entry in data["species"]:
        try:
            atom=ProtoAtom(**entry)
        except TypeError as e:
            raise ValueError(f"{path}: {entry!r} species is invalid: {e}") from e
        if atom.id in species:
            raise ValueError(f"{path}: '{atom.id}' is a duplicate name")
        if atom.radius<=0:
            raise ValueError(f"{path}: Species {atom.id} has radius <= 0")
        species[atom.id]=atom
    try:
        config=WorldConfig(**data["config"])
    except TypeError as e:
        raise ValueError(f"{path}: 'config' section is invalid")
    return World(species=species,config=config)