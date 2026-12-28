"""layers_3dpbc with the NdFeB materials (see ndfeb_materials): hard NdFeB 1.61 T, 4.3 MJ/m^3, 7.7 pJ/m; soft 0.5 T,
K = 0, 7.7 pJ/m. The same stacks and layer normals; reference: hard_only_ndfeb.
"""
from pipeline.campaigns.layers_3dpbc import RUNS as BASE
from pipeline.campaigns.ndfeb_materials import with_ndfeb

NAME = "layers_3dpbc_ndfeb"
RUNS = with_ndfeb(BASE)
