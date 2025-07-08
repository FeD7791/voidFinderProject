import binascii
import hashlib
import requests
import subprocess
from pathlib import Path

import attr

from platformdirs import user_cache_dir

from tqdm import tqdm


class EnvironmentABC:
    def run(self, exe, *args):
        raise NotImplementedError()


# =============================================================================
# PATHS
# =============================================================================


@attr.define(frozen=True)
class GetEnv:
    CACHE_PATH = Path(user_cache_dir("voidfinder-toolkit"))
    MAIN_URL = "https://iate.oac.uncor.edu/~aschachner/vft-images/"
    POPCORN = "vft-1.0-popcorn.sif"
    ZOBOV = "vft-1.0-zobov.sif"

    @staticmethod
    def get_enviroment(finder_option):
        return Apptainer.from_url(
            GetEnv.MAIN_URL + finder_option, finder_option
        )

    @staticmethod
    def check_sif(finder_option):
        return (GetEnv.CACHE_PATH / finder_option).exists()


################
# Host interface
################


class Host(EnvironmentABC):
    def __init__(self, path):
        base = Path(path)

        if not base.is_dir():
            raise ValueError(f"'{path}' is not a valid directory")

        self._base = base

    def run(self, exe, *args):
        exe_realpath = str(self._base / exe)

        subprocess.run([exe_realpath, *args])


#####################
# Apptainer interface
#####################


class Apptainer(EnvironmentABC):
    def __init__(self, path):
        self._path = path  # Inicializamos con un path

    @staticmethod
    def from_url(url, path):
        # Si yo uso esto, doy un path, y me inicializa un Apptainer con stored_path
        stored_path = get_or_fetch_from(path, url, post_sig_check=True)
        return Apptainer(stored_path)

    def run(self, exe, *args):
        subprocess.run(["apptainer", "run", f"{self._path}", exe, *args])


_CACHE_PATH = Path(user_cache_dir("voidfinder-toolkit"))
_HASH_BUF_SIZE = 65536


##################
# Public interface
##################


def as_temp_path(path):
    return _CACHE_PATH / path


def get_or_fetch_from(filename, url, *, post_sig_check=True):
    """
    Retrieve a file from cache or download it from a URL if not present or
    invalid.

    This function checks if the file specified by `filename` exists in the
    local cache and passes a signature check. If not, it downloads the file
    from the provided `url`, saves it under the cache directory, and optionally
    verifies its integrity.

    Parameters
    ----------
    filename : str or Path
        The name of the file to store or retrieve from the cache directory.
    url : str
        The URL to download the file from if not already cached or if the
        cached file fails the signature check.
    post_sig_check : bool, optional
        Whether to perform a signature check on the file after downloading.
        Default is True.

    Returns
    -------
    pathlib.Path
        The path to the cached (or newly downloaded) file.

    Raises
    ------
    IOError
        If the file could not be downloaded or written to the cache directory.
    ValueError
        If the signature check fails after downloading (only when
        `post_sig_check` is True).

    Notes
    -----
    The function uses a global `_CACHE_PATH` variable to determine where to
    store cached files. It also relies on helper functions `_get_sig`,
    `_sig_check`, and `_raw_fetch_into` for fetching and validating the file.

    Examples
    --------
    >>> path = get_or_fetch_from("example.txt", "https://example.com/data.txt")
    >>> print(path.read_text())
    """
    out_filepath = _CACHE_PATH / filename
    sig = _get_sig(url)

    # check if the file is already downloaded and is valid
    if out_filepath.is_file() and _sig_check(out_filepath, sig):
        return out_filepath

    # TODO: maybe handle this in a more robust way.
    #       consider using tempfile.TemporaryDirectory as fallback.
    if not _CACHE_PATH.is_dir():
        _CACHE_PATH.mkdir(parents=True, exist_ok=True)

    # stream the get request into the output file
    with open(out_filepath, "wb") as file:
        _raw_fetch_into(url, lambda data: file.write(data))

    if post_sig_check:
        _sig_check(out_filepath, sig, raise_on_failure=True)

    return out_filepath


# =============================================================================
# UTILS: get_or_fetch_from
# =============================================================================


def _raw_fetch_into(url, writer):
    response = requests.get(url, stream=True)

    total_size = int(response.headers.get("content-length", 0))
    block_size = 1024

    with tqdm(
        total=total_size,
        unit="B",
        unit_scale=True,
        bar_format="{l_bar}{bar:15}{r_bar}{bar:-10b}",
    ) as progress_bar:
        content_name = url.rsplit("/", 1)[-1]
        progress_bar.set_description(f"Fetch '{content_name}'")

        for data in response.iter_content(block_size):
            progress_bar.update(len(data))
            writer(data)

    if total_size != 0 and progress_bar.n != total_size:
        raise RuntimeError(f"Could not download from {url}")


def _compute_file_sum(filename, hash_=None):
    if not hash_:
        hash_ = hashlib.sha256()

    with open(filename, "rb") as file:
        while True:
            data = file.read(_HASH_BUF_SIZE)

            if not data:
                break

            hash_.update(data)

    return hash_.digest()


def _get_sig(url):
    sig_url = f"{url}.sig"
    sig_buf = bytearray()

    _raw_fetch_into(sig_url, lambda data: sig_buf.extend(data))

    return sig_buf.rstrip()


def _sig_check(filename, sig, *, raise_on_failure=False):
    file_sum = _compute_file_sum(filename)
    raw_sig = binascii.unhexlify(sig)

    check_success = raw_sig == file_sum

    if not check_success and raise_on_failure:
        raise RuntimeError(
            f"""sha256 sigcheck failure for '{filename}'
        \texpected sum: '{raw_sig.hex()}'
        \tcomputed sum: '{file_sum.hex()}'"""
        )

    return check_success
