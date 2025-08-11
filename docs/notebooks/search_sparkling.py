import numpy as np
from astropy.cosmology import FlatLambdaCDM
import pathlib

from voidfindertk.sparkling import BoxSparkling

from voidfindertk.io import read_table
from voidfindertk.environments import Host


dataset_path = pathlib.Path("datasets/fiducial_tracers.csv")
workdir = pathlib.Path("./workdir")
box = read_table(dataset_path, skiprows=1, usecols=range(1,7), sep=",", names = ['x','y','z','vx','vy','vz'])

cosmo = FlatLambdaCDM(H0=70, Om0=0.3, Tcmb0=2.725)
boxrd = box.set_redshift(redshift=0.5)
boxrd = boxrd.add_redshift_dist(cosmo=cosmo)

host = Host(prefix="/home/jorgefederico/vftk/Sparkling/build")

sparkling = BoxSparkling(
    omp_cores=4,
    boxsize=box.size(),
    maxradiussearch=50,
    deltathreshold=-0.8,
    workdir=workdir,
    env=host

)

sparkling.find(box=boxrd)