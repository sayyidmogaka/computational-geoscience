"""Reading micro-CT volumes.

Most public digital-rock datasets (e.g. Digital Rocks Portal) ship as raw
binary volumes: no header, you must know shape, dtype and byte order from
the dataset page.  Getting these wrong gives a "striped" or sheared image -
always look at a slice before doing anything else.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np


def load_raw(path, shape, dtype="uint8", order="C", byteorder="<"):
    """Load a headerless .raw/.ubc volume. shape = (nz, ny, nx) for C order."""
    dt = np.dtype(dtype).newbyteorder(byteorder)
    vol = np.fromfile(Path(path), dtype=dt)
    n = int(np.prod(shape))
    if vol.size != n:
        raise ValueError(f"file has {vol.size} values, shape {shape} needs {n}")
    return vol.reshape(shape, order=order)


def load_tiff_stack(path_or_glob):
    """Load a multi-page TIFF or a folder of 2D TIFF slices."""
    import glob

    from skimage import io
    p = str(path_or_glob)
    files = sorted(glob.glob(p)) if any(ch in p for ch in "*?") else [p]
    if len(files) == 1:
        return io.imread(files[0])
    return np.stack([io.imread(f) for f in files])


def crop_centre(vol, size):
    """Central cube - real scans have cylindrical field of view and edge artefacts."""
    s = [(n - size) // 2 for n in vol.shape]
    return vol[tuple(slice(a, a + size) for a in s)]
