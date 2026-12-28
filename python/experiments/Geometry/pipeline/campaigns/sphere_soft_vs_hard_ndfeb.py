"""sphere_soft_vs_hard with the NdFeB materials (see ndfeb_materials): hard NdFeB 1.61 T, 4.3 MJ/m^3, 7.7 pJ/m;
soft 0.5 T, K = 0, 7.7 pJ/m. The same spheres, field and boundaries; reference: hard_only_ndfeb.
"""
from pipeline.campaigns.ndfeb_materials import with_ndfeb
from pipeline.campaigns.sphere_soft_vs_hard import RUNS as BASE

NAME = "sphere_soft_vs_hard_ndfeb"
RUNS = with_ndfeb(BASE)
