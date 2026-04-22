import pathlib
import gc
import pickle
import tempfile

import numpy as np

import matplotlib.pyplot as plt


from voidfindertk.core.voids.accessors import void_stacking
from voidfindertk.core.pipeline.pipeline import GridPipeline
from voidfindertk.io import load_from_pickle



SHOT_NOISE_RADIUS = {
    "zobov_volume" : 10**1.5,
    "zobov_density" : 10**1.35,
    "svf" : 10**1.35,
    "popcorn" :  10**1.35,
    "sparkling" : 10**1.35,
    "pylians" : 10**1.35,
    "revolver" : 10**1.35,
}
RADIAL_BINS = np.linspace(0,100, 50)

def _load(path):
    with open(path, "rb") as f:
        return pickle.load(f)


def test_pipelin(sparkling_voids):


    bins_s = void_stacking.BinsScheeme(
        radial_bins=RADIAL_BINS,
        mu_s_bins=(np.linspace(-1, 1, 10), RADIAL_BINS),
        sigma_pi_bins=(RADIAL_BINS, RADIAL_BINS),
        vsf_bins=np.linspace(SHOT_NOISE_RADIUS["sparkling"], 60, 40),
        vef_bins=np.linspace(-1, 2, 40),
        grid_radius_bins=np.linspace(SHOT_NOISE_RADIUS["sparkling"], 60, 20),
        grid_mean_dens_bins=np.linspace(-1, 1, 20),
        grid_get_index_radius_bins=np.array([16 , 19, 22 , 26 ]),
        grid_get_index_mean_dens_bins=np.array([-0.1, 0.0,  0.1,  0.3])
    )






    with tempfile.TemporaryDirectory() as dir:

        dir = pathlib.Path(dir)
        
        pipeline = GridPipeline(
        bins_scheeme=bins_s,
        output_pickle_path=pathlib.Path(dir),
        )

        for n in np.arange(1,5,1):
            voids = sparkling_voids
            index = voids.filter_by(
                parameter="radius",
                min_=SHOT_NOISE_RADIUS["sparkling"],
                max_=200
                )
            voids = voids.filter_by_index(index=index)
            voids = voids.perform_nn_search(
                    max_rad=100,
                    search_type="fixed_scale",
                    nn_search_method="kdtree_point_bubble",
                    workers=16
                )
            voids = voids.voids_velocity()
            voids = voids.grid(
                void_radius_bins=bins_s.grid_radius_bins,
                mean_density_bins=bins_s.grid_mean_dens_bins,
                mean_dens_void_radius_range=[2,3],
            )



            pipeline.update(voids=voids)

        pipeline_ = _load(pathlib.Path(dir) / "pipeline.pkl")

        pipeline.radial_void_stacking.update_global_properties.catalog_volume
        pipeline_.radial_void_stacking.update_global_properties.catalog_volume
        import ipdb;ipdb.set_trace()



