#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2023 - 2025, Bustillos Federico, Gualpa Sebastian, Cabral Juan,
#                            Paz Dante, Ruiz Andres, Correa Carlos, Alvaro Roy
#                            Schachner
# License: MIT
# Full Text: https://github.com/FeD7791/voidFinderProject/blob/dev/LICENSE.txt
# All rights reserved.

# =============================================================================
# DOCS
# =============================================================================

"""Module for apptainer utilities."""

# =============================================================================
# IMPORTS
# =============================================================================

import binascii
import hashlib
from pathlib import Path


from platformdirs import user_cache_dir

import requests

from tqdm import tqdm


from .arch import arch_name


# =============================================================================
# FETCH IMAGE
# =============================================================================


def _raw_fetch_into(url, writer):
    """
    Fetch from a URL, streaming its contents into a writer, reporting the
    progress into the console.

    Parameters
    ----------
    url : str
        Source of the request.
    writer : Callable
        Function that reacts to a piece of content, i.e. writing it into a
        file or a buffer.
    """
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
        raise IOError(f"Could not download from {url}")


# =============================================================================
# SIGCHECK
# =============================================================================

_HASH_BUF_SIZE = 65536


def _compute_file_sum(filename, *, hash_=None):
    """Compute the sum of a file.

    Parameters
    ----------
    filename : pathlike
        Name of the file.
    hash_ : Hasher, optional
        Hash algorithm to use, default is sha256.
    """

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
    """Attempt to fetch a sigfile of a resource and store it in memory.

    Parameters
    ----------
    url : str
        Source of the original resource.
    """

    sig_url = f"{url}.sig"
    sig_buf = bytearray()

    _raw_fetch_into(sig_url, lambda data: sig_buf.extend(data))

    return sig_buf.rstrip()


def _sig_check(filename, sig, *, hash_=None, raise_on_failure=False):
    """Compute and check the signature of a file.

    Parameters
    ----------
    filename : pathlike
        Name of the file.
    sig : bytearray
        Signature to check the file against.
    hash_ : Hasher, optional
        Hash algorithm to use, default is sha256.
    raise_on_failure:
        Raise an exception if the signature check fails.
    """

    file_sum = _compute_file_sum(filename, hash_=hash_)
    raw_sig = binascii.unhexlify(sig)

    check_success = raw_sig == file_sum

    if not check_success and raise_on_failure:
        raise RuntimeError(
            f"""sha256 sigcheck failure for '{filename}'
        \texpected sum: '{raw_sig.hex()}'
        \tcomputed sum: '{file_sum.hex()}'"""
        )

    return check_success


# =============================================================================
# CACHE
# =============================================================================

_CACHE_PATH = Path(user_cache_dir("voidfindertk"))


def _as_cache_path(path):
    # TODO: maybe handle this in a more robust way.
    #       consider using tempfile.TemporaryDirectory as fallback.
    if not _CACHE_PATH.is_dir():
        _CACHE_PATH.mkdir(parents=True, exist_ok=True)

    return _CACHE_PATH / path


# =============================================================================
# IMAGE FETCHING
# =============================================================================

_PREFIX = "vft"
# TODO: sync this with __version__
_VERSION = "1.0"
_ARCH = arch_name()
_UPSTREAM = "https://iate.oac.uncor.edu/~aschachner/vft-images"

IMAGE_FULL_NAME = f"{_PREFIX}-{_VERSION}-{_ARCH}.sif"
IMAGE_UPSTREAM = f"{_UPSTREAM}/{IMAGE_FULL_NAME}"


def fetch_current_release(*, sig_check=True):
    """
    Retrieve the release of the voidfinder toolkit that matches the current
    release of the library.

    Parameters
    ----------
    sig_check : bool, optional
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
    RuntimeError
        If the signature check fails after downloading (only when `sig_check`
        is True).
    """
    url = IMAGE_UPSTREAM
    filename = IMAGE_FULL_NAME

    out_filepath = _as_cache_path(filename)

    # check if the file is already downloaded and is valid
    if out_filepath.is_file():
        return out_filepath

    # stream the get request into the output file
    with open(out_filepath, "wb") as file:
        _raw_fetch_into(url, lambda data: file.write(data))

    sig = _get_sig(url)
    if sig_check:
        _sig_check(out_filepath, sig, raise_on_failure=True)

    return out_filepath
