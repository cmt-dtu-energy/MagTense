"""Reference for the NdFeB campaigns: the hard phase alone (NdFeB, see ndfeb_materials), no inclusion.

hard_only with the NdFeB materials: the same field and the same two boundaries (3D PBC in a closed circuit, the 2D
film with its mean demag field).
"""
from pipeline.campaigns.hard_only import RUNS as BASE
from pipeline.campaigns.ndfeb_materials import with_ndfeb

NAME = "hard_only_ndfeb"
RUNS = with_ndfeb(BASE)
