"""Old entry point for Copernicus Marine downloads; use :mod:`environmentaltools.download.copernicus`."""

import warnings
from pathlib import Path

from .._deprecation import REMOVAL
from .copernicus import marine


def descargar_copernicus(dataset_id, dataset_version, variables, coords, fechas, output_path):
    """Download a box of a Copernicus Marine dataset to ``output_path/oleaje_<start date>.nc``.

    Deprecated: use :func:`environmentaltools.download.copernicus.marine`. Unlike before, an error of the download
    is raised instead of printed.

    Args:
        dataset_id (str): Identifier of the Copernicus dataset.
        dataset_version (str): Version of the dataset to be downloaded.
        variables (list): List of variables to include in the subset.
        coords (dict): Spatial limits (``lon_min``, ``lon_max``, ``lat_min``, ``lat_max``).
        fechas (dict): Time range (``inicio``, ``fin``).
        output_path (str): Directory path where the file will be saved.

    Returns:
        Path: The file written.
    """
    warnings.warn("environmentaltools.download.descargar_copernicus is deprecated and will be removed in version "
                  f"{REMOVAL}; use environmentaltools.download.copernicus.marine instead.", DeprecationWarning,
                  stacklevel=2)
    return marine(dataset_id, Path(output_path) / f"oleaje_{fechas['inicio'][:10]}.nc", variables=variables,
                  lon=(coords["lon_min"], coords["lon_max"]), lat=(coords["lat_min"], coords["lat_max"]),
                  start=fechas["inicio"], end=fechas["fin"], version=dataset_version, overwrite=True,
                  coordinates_selection_method="strict-inside")
