# I/O, Visualization, and Utilities

## Multi-Format I/O (`mGFD.io`)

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

## Visualization (`mGFD.viz`)

::: mGFD.viz
    options:
      members:
        - plot_stationary
        - plot_transient
        - plot_transient_steps

## Adapters and Triangulation (`mGFD.utils`)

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

## Temporal CFL Estimator (`mGFD.temporal`)

::: mGFD.temporal
    options:
      members:
        - estimate_cfl_dt

## Exceptions (`mGFD.exceptions`)

::: mGFD.exceptions
    options:
      members:
        - mGFDError
        - CloudShapeError
        - InputTypeError
        - DimensionMismatchError
        - OperatorFormatError
        - ParameterError
