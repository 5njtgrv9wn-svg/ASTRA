"""Entry point for the mesh team: from model.api import load"""
import importlib

NAMES = ("naca0012", "rae2822", "onera_m6", "crm_wb", "crm_wbt")
_cache = {}


def load(name):
    if name not in NAMES:
        raise KeyError("unknown geometry %r; known: %s" % (name, ", ".join(NAMES)))
    if name not in _cache:
        try:
            mod = importlib.import_module("model." + name)
        except ModuleNotFoundError as e:
            if e.name != "model." + name:
                raise
            raise NotImplementedError("%s is not built yet" % name) from None
        _cache[name] = mod.build()
    return _cache[name]
