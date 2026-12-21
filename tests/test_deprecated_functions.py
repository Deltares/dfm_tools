# -*- coding: utf-8 -*-
"""
Created on Sat Jun 28 09:28:52 2025

@author: veenstra
"""

import dfm_tools as dfmt  # imported for exec
import pytest

list_functions = [
    'generate_bndpli',
    'get_ncmodeldata',
    'get_netdata',
    'get_ugrid_verts',
    'get_varnamefromattrs',
    'interp_regularnc_to_plipoints',
    'open_dataset_extra',
    'plot_background',
    'plot_netmapdata',
    'preprocess_hirlam',
    'preprocess_ini_cmems_to_nc',
    'read_bcfile',
    'read_timfile',
    'scatter_to_regulargrid',
    'velovect',
    'write_bcfile',
    'write_timfile',
]

def test_deprecated_functions():
    for func in list_functions:
        with pytest.raises(DeprecationWarning):
            exec(f"dfmt.{func}()")
