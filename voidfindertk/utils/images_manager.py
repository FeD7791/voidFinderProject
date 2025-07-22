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

"""TODO:"""

# =============================================================================
# IMPORTS
# =============================================================================

import binascii
import hashlib
import requests

from pathlib import Path
from platformdirs import user_cache_dir
from tqdm import tqdm

# =============================================================================
# PRIVATE CONSTANTS
# =============================================================================

_CACHE_PATH = Path(user_cache_dir("voidfindertk"))
_HASH_BUF_SIZE = 65536

# =============================================================================
# PRIVATE METHODS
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
# PUBLIC INTERFACE
# =============================================================================


def as_temp_path(path):
    """
    Prepend a temporary prefix to a path.
    """
    return _CACHE_PATH / path


def get_or_fetch_from(filename, url, *, sig_check=True):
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

    Examples
    --------
    >>> path = get_or_fetch_from("example.txt", "https://example.com/data.txt")
    >>> print(path.read_text())
    """
    out_filepath = Path(filename)

    # check if the file is already downloaded and is valid
    if out_filepath.is_file():
        return out_filepath

    # TODO: maybe handle this in a more robust way.
    #       consider using tempfile.TemporaryDirectory as fallback.
    if not _CACHE_PATH.is_dir():
        _CACHE_PATH.mkdir(parents=True, exist_ok=True)

    # stream the get request into the output file
    with open(out_filepath, "wb") as file:
        _raw_fetch_into(url, lambda data: file.write(data))

    sig = _get_sig(url)
    if sig_check:
        _sig_check(out_filepath, sig, raise_on_failure=True)

    return out_filepath
