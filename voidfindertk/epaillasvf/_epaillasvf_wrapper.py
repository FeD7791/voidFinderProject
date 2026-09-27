import pathlib



def build_params(input_params:dict):

    param_keys = [
        "tracers_filename",
        "tracers_fileformat",
        "handle",
        "density_threshold",
        "box_size",
        "seeds_method",
        "nseeds",
        "rvoid_max",
        "nthreads",
        "use_weights",
        "nshifts",
        "overlap_factor",
        "ngrid"
    ]
    new_dict = {}

    for key, value in input_params.items():
        key_ = key.lstrip("_")
        if key_ in param_keys:
            new_dict[key_] = str(value) if isinstance(
                value, pathlib.Path) else value
        else:
            pass
    return new_dict

