Download module
===============

The **download** module provides utilities for downloading environmental data from various 
online sources including CORDEX climate data, Google Earth Engine, Marine Copernicus (ERA5), 
OpenStreetMap imagery, and Google Maps.

.. automodule:: environmentaltools.download
   :members:
   :undoc-members:
   :show-inheritance:
   :no-index:


.. currentmodule:: environmentaltools.download

CORDEX Data
-----------

Functions for downloading CORDEX climate model data from ESGF nodes.

.. autosummary::
   :toctree: _autosummary

   query_esgf_catalog
   download_esgf_dataset
   download_with_config

Google Earth Engine
-------------------

Functions for downloading satellite imagery from Google Earth Engine.

.. autosummary::
   :toctree: _autosummary

   initialize_earth_engine
   create_study_area_geometry
   calculate_vegetation_indices
   create_sentinel2_collection
   download_image_with_geemap
   download_single_sentinel2_image
   download_sentinel2_images

Google Maps
-----------

Classes and functions for downloading Google Maps imagery.

Classes
~~~~~~~

.. autosummary::
   :toctree: _autosummary

   GoogleMapsLayers
   GoogleMapDownloader

Functions
~~~~~~~~~

.. autosummary::
   :toctree: _autosummary

   download_google_maps_image

OpenStreetMap
-------------

Functions for downloading and visualizing OpenStreetMap imagery.

.. autosummary::
   :toctree: _autosummary

   download_openstreet_map
   create_osm_image
   calculate_extent

Copernicus Marine and Climate Data Store
----------------------------------------

Four functions download any product of Copernicus Marine (gridded or in situ) and of the Climate Data Store in
the same way: they skip what is already downloaded, never leave a half-written file, raise a clear error when a
download fails and return the paths. Credentials: ``copernicusmarine login`` (once) and ``~/.cdsapirc``.

.. code-block:: python

   from environmentaltools.download import copernicus as cop

   # wave reanalysis at the grid point nearest to a buoy (a pair in lon/lat gives a box)
   cop.marine("cmems_mod_med_wav_my_4.2km_PT1H-i", "data/reanalysis.nc", variables=["VHM0", "VTPK"],
              lon=-2.34, lat=36.57, start="1998-01-01", end="2023-12-31")
   # full record of a buoy (In Situ TAC) and its good data as a table
   files = cop.marine_files("cmems_obs-ins_med_phybgcwav_mynrt_na_irr", "data/buoy", part="history",
                            filter="*TS_MO_6100198.nc")
   buoy = cop.read_insitu(files[0], ["VHM0", "VTPK", "VMDR"])
   # any CDS dataset, one request per year
   cop.cds("sis-ocean-wave-timeseries", request, "data/historical_{year}.zip", split="year")

.. currentmodule:: environmentaltools.download.copernicus

.. autosummary::
   :toctree: _autosummary

   marine
   marine_files
   cds
   read_insitu

``descargar_copernicus`` and the download of ``ProjectionDataConfig``/``ProjectionDownloader`` are deprecated
(they warn and call these functions).

EMODnet Bathymetry
------------------

The digital terrain model of Europe's seas (~115 m) in a box, through the EMODnet web coverage service, in tiles
(the service refuses large requests and fails now and then, so each tile is retried), written as a NetCDF with
``elevation`` (m, positive up).

.. code-block:: python

   from environmentaltools.download import emodnet
   emodnet.bathymetry("data/bathymetry.nc", lon=(-4.0, -1.5), lat=(36.3, 37.0))

.. currentmodule:: environmentaltools.download.emodnet

.. autosummary::
   :toctree: _autosummary

   bathymetry

.. currentmodule:: environmentaltools.download

Marine Copernicus (ERA5)
------------------------

Classes and functions for downloading ERA5 reanalysis data from the Copernicus Climate Data Store.

Configuration
~~~~~~~~~~~~~

.. autosummary::
   :toctree: _autosummary

   ERA5DataDownloadConfig

Download
~~~~~~~~

.. autosummary::
   :toctree: _autosummary

   ERA5DataDownloader

Processing
~~~~~~~~~~

.. autosummary::
   :toctree: _autosummary

   ERA5DataProcessor

Main Functions
~~~~~~~~~~~~~~

.. autosummary::
   :toctree: _autosummary

   download_era5_data


Marine Copernicus (Projections)
-------------------------------

Classes and functions for downloading projections data from the Copernicus Climate Data Store.

Configuration
~~~~~~~~~~~~~

.. autosummary::
   :toctree: _autosummary

   ProjectionDataConfig

Download
~~~~~~~~

.. autosummary::
   :toctree: _autosummary

   ProjectionDownloader

Processing
~~~~~~~~~~

.. autosummary::
   :toctree: _autosummary

   ProjectionProcessor


Copernicus Marine (General)
---------------------------

Main Functions
~~~~~~~~~~~~~~

.. autosummary::
   :toctree: _autosummary

   descargar_copernicus


