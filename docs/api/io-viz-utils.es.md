# Archivos, visualización y utilidades

## Entrada y salida multiformato (`mGFD.io`)

::: mGFD.io
    options:
      members:
        - load_cloud
        - load_points
        - save_solution
        - export_vtk
        - export_stationary_vtk
        - export_transient_vtk
        - SUPPORTED_CLOUD_FORMATS

## Visualización (`mGFD.viz`)

::: mGFD.viz
    options:
      members:
        - plot_stationary
        - plot_transient
        - plot_transient_steps

## Adaptadores y triangulación (`mGFD.utils`)

::: mGFD.utils
    options:
      members:
        - get_valid_triangulation
        - poly_area
        - get_aspect_and_bounds
        - extract_cloud
        - repack_solution
        - solution_to_dataframe
        - solution_to_xarray

## Estimador temporal CFL (`mGFD.temporal`)

::: mGFD.temporal
    options:
      members:
        - estimate_cfl_dt

## Excepciones (`mGFD.exceptions`)

::: mGFD.exceptions
    options:
      members:
        - mGFDError
        - CloudShapeError
        - InputTypeError
        - DimensionMismatchError
        - OperatorFormatError
