"""Compile the supplied reference source; NEVER launch a CFD calculation."""
from pathlib import Path
import argparse
import json
import os
import shutil
import subprocess

ROOT = Path(__file__).resolve().parents[1]
NAMES = ['mod_common', 'mod_flowarray', 'mod_stl_sdf', 'mod_rotor_motion',
         'mod_ibm_surface_velocity', 'mod_ibm_coupled_targets',
         'mod_ibm_pressure_neumann', 'mod_movingIBM', 'mod_poiss_mgbicg',
         'lica_sgs', 'lica_movingIBM', 'lica_sphere', 'poiss_mgbicgstab',
         'ambient_boundaries', 'lica']
FLAGS = ['-std=legacy', '-fopenmp', '-fdefault-integer-8', '-fdefault-real-8',
         '-fdefault-double-8', '-ffree-line-length-none', '-O2']


def compiler_env(name):
    found = shutil.which(name)
    if not found:
        raise SystemExit('gfortran not found; specify --compiler with its full path')
    compiler = str(Path(found).resolve())
    env = os.environ.copy()
    env['PATH'] = str(Path(compiler).parent) + os.pathsep + env.get('PATH', '')
    env.update(OMP_NUM_THREADS='1', OMP_DYNAMIC='FALSE', OPENBLAS_NUM_THREADS='1')
    return compiler, env


