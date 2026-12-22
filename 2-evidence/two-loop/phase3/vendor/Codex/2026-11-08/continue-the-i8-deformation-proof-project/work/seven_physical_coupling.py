"""Physical diagonal SO5 coupling in the retained split flavour frame."""
import importlib.util
import internal_rank_one_m5_coupling as source
spec=importlib.util.spec_from_file_location('seven_physical_clebsch',source.__file__)
engine=importlib.util.module_from_spec(spec)
spec.loader.exec_module(engine)
def physical_root(poly,short=False,lower=False):
    result=source.polyH(poly,short,lower)
    return {e:-c for e,c in result.items()} if short else result
engine.polyH=physical_root
highest_pairs=engine.highest_pairs
paired_terms=engine.paired_terms
